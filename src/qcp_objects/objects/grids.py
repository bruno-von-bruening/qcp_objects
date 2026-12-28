# Interaction maps
import hashlib
from pathlib import Path
from typing import Literal, NamedTuple

from pydantic import Field, computed_field, model_validator
from qcp_global_utils.environment.file_handling import dump_content_to_file

from . import *
from .surface_files import read_surface_file, write_surface_file
from qcp_objects.config.units import WAVENUMBER_TO_KJ_MOL, conversion_factor

from qcp_objects.util.import_helper import myBaseModel

class SurfaceTopology(NamedTuple):
    num_bodies: int
    genus: int


class SurfaceMetadata(myBaseModel):
    num_vertices: int=-1
    num_faces: int=-1
    num_bodies: int | None = Field(default=None, ge=1)
    genus: int | None = Field(default=None, ge=0)
    iso_density_value: float | None = None

class TriangulatedSurface(myBaseModel):
    """A triangular mesh with optional density-contour metadata and vertex weights."""

    input_file: str | None = None
    output_file: str | None = None
    vertices: mynpar
    length_units: str
    faces: mynpar
    meta: SurfaceMetadata
    weight_type: Literal["triangle_surfaces", "explicit"] = "triangle_surfaces"
    weights: list[float] | None = Field(default=None, exclude=True)

    def __init__(self, inp=None, mode="grid", **kwargs):
        # All supported input formats share one validation and metadata path.
        if isinstance(inp, (str, Path)) and str(inp) != "empty":
            path = str(inp)
            if not os.path.isfile(path):
                raise FileNotFoundError(path)
            fields = {"input_file": path, **self.read_file(path)}
        elif isinstance(inp, dict):
            fields = self.process_dict(inp)
        elif inp is None or isinstance(inp, str) and inp == "empty":
            fields = {}
        else:
            raise TypeError(f"Unsupported mesh input {type(inp).__name__}")

        # Preserve input-file fields when callers also supply equivalent values.
        for key, value in kwargs.items():
            if key not in fields:
                fields[key] = value
            elif value is not None and fields[key] is not None and not np.array_equal(value, fields[key]):
                raise ValueError(f"Conflicting mesh field {key}")

        # Normalize nested and legacy flat contour metadata before model validation.
        metadata = fields.pop("meta", {})
        metadata = metadata.model_dump() if isinstance(metadata, SurfaceMetadata) else dict(metadata)
        for key in SurfaceMetadata.model_fields:
            if key in fields:
                metadata[key] = fields.pop(key)
        fields["meta"] = SurfaceMetadata(**metadata)

        # Decode weights and verify the geometry of saved meshes.
        hashes = {k: fields.pop(k) for k in ("grid_points_sha256", "triangles_sha256", "weights_sha256") if k in fields}
        stored = fields.pop("_weights", None)
        rule = fields.get("weight_type", "triangle_surfaces")
        if stored is not None and rule == "explicit" and "weights" not in fields:
            fields["weights"] = stored.get(rule)
        super().__init__(**fields)
        self.meta.num_vertices = len(self.vertices)
        self.meta.num_faces = len(self.faces)
        if hashes:
            self._verify_hashes(hashes)
        if self.weight_type == "explicit" or stored is not None:
            resolved = self.get_weights()
            if stored is not None:
                saved = np.asarray(stored.get(rule), dtype=float)
                if saved.shape != resolved.shape:
                    raise ValueError("Stored mesh weights have the wrong shape")
                if not np.allclose(resolved, saved, rtol=1e-13, atol=0):
                    # Earlier surface files stored the raw shares or explicit inputs.
                    raw = self.vertix_area_part() if rule == "triangle_surfaces" else self.weights
                    if not np.allclose(raw, saved, rtol=1e-13, atol=0):
                        raise ValueError("Stored mesh weights disagree with the active weighting rule")

    @computed_field
    @property
    def grid_points_sha256(self) -> str:
        """SHA-256 of ordered xyz triples in bohr, C-order little-endian float64."""
        points = np.asarray(self.vertices, dtype="<f8")
        if points.ndim != 2 or points.shape[1] != 3:
            raise ValueError("Expected three coordinates per grid point")
        factor = conversion_factor(self.length_units, "BOHR")
        if factor != 1:
            points = points * factor
        return hashlib.sha256(np.ascontiguousarray(points, dtype="<f8")).hexdigest()

    @computed_field
    @property
    def triangles_sha256(self) -> str:
        """SHA-256 of ordered, zero-based triangle triples in little-endian int64."""
        faces = np.asarray(self.faces)
        if faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in "iu":
            raise ValueError("Expected three integer vertex indices per triangle")
        if faces.size and (faces.min() < 0 or faces.max() >= len(self.vertices)):
            raise ValueError("Triangle vertex index outside the surface")
        return hashlib.sha256(np.ascontiguousarray(faces, dtype="<i8")).hexdigest()

    def get_areas(self):
        """Return one triangle area per face, in squared mesh units."""
        # Validate connectivity before indexing the coordinate array.
        vertices = np.asarray(self.vertices, dtype=float)
        faces = np.asarray(self.faces)
        if faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in "iu" or not faces.size:
            raise ValueError("Expected a triangular surface to compute vertex area weights")
        if faces.min() < 0 or faces.max() >= len(vertices):
            raise ValueError("Triangle vertex index outside the surface")

        # The cross-product magnitude is twice the triangle area.
        a, b, c = vertices[faces].transpose(1, 0, 2)
        areas = np.linalg.norm(np.cross(b - a, c - a), axis=1) / 2
        if not np.isfinite(areas).all() or (areas < 0).any():
            raise ValueError("Triangle areas must be finite and nonnegative")
        return areas

    def vertix_area_part(self, vertex=None):
        """Return one third of the incident triangle areas, for one vertex or all vertices."""
        # Accumulate each face's three contributions in one pass.
        areas = self.get_areas()
        faces = np.asarray(self.faces)
        if vertex is None:
            return np.bincount(faces.ravel(), weights=np.repeat(areas / 3, 3), minlength=len(self.vertices))
        if not isinstance(vertex, (int, np.integer)) or not 0 <= vertex < len(self.vertices):
            raise IndexError("Vertex index outside the surface")
        return areas[(faces == vertex).any(axis=1)].sum() / 3

    def get_weights(self, weight_type=None):
        """Return dimensionless per-vertex weights normalized to sum to one."""
        # Choose raw surface-area shares or the supplied explicit weights.
        rule = self.weight_type if weight_type is None else weight_type
        if rule == "triangle_surfaces":
            weights = self.vertix_area_part()
        elif rule == "explicit":
            weights = np.asarray(self.weights, dtype=float)
        else:
            raise ValueError(f"Unknown mesh weight type {rule!r}")
        if (weights.shape != (len(self.vertices),) or not np.isfinite(weights).all()
                or (weights < 0).any() or not weights.any()):
            raise ValueError(f"{rule.capitalize()} weights require one finite nonnegative weight per vertex and positive total weight")

        # Scaling first also handles finite explicit inputs whose unscaled sum would overflow.
        if self.weight_type == "explicit" and abs(weights.sum(dtype=np.longdouble) - 1) <= np.finfo(float).eps:
            return weights.copy()
        scaled = weights / weights.max()
        return scaled / scaled.sum()

    @computed_field
    @property
    def _weights(self) -> dict[str, list[float]]:
        """Surface weights indexed by quadrature rule, in vertex order."""
        return {self.weight_type: self.get_weights().tolist()}

    @computed_field
    @property
    def weights_sha256(self) -> str:
        """SHA-256 of normalized vertex weights in order as little-endian float64."""
        weights = np.ascontiguousarray(self.get_weights(), dtype="<f8")
        return hashlib.sha256(weights.tobytes()).hexdigest()

    def _verify_hashes(self, data):
        for key in ("grid_points_sha256", "triangles_sha256", "weights_sha256"):
            if data.get(key) != getattr(self, key):
                raise ValueError(f"Surface {key} mismatch")

    def closed_topology(self) -> SurfaceTopology:
        """Measure connected surfaces and total genus, rejecting invalid closed meshes."""
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import connected_components

        # Validate vertex references before using them as array indices.
        faces = np.asarray(self.faces)
        if (faces.ndim != 2 or faces.shape[1] != 3 or not faces.size
                or not np.issubdtype(faces.dtype, np.integer)
                or faces.min() < 0 or faces.max() >= len(self.vertices)):
            raise ValueError("Expected triangles with valid vertex indices")

        # Each edge must be shared by two faces traversing it in opposite directions.
        edges = faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2)
        start, end = edges.T
        if np.any(start == end):
            raise ValueError("Triangle contains a repeated vertex")
        _, edge_ids, counts = np.unique(
            np.sort(edges, axis=1), axis=0, return_inverse=True, return_counts=True,
        )
        ids = edge_ids.ravel()
        if not np.all(counts == 2):
            raise ValueError("Every edge must belong to exactly two triangles")
        if not np.all(np.bincount(ids, weights=start < end) == 1):
            raise ValueError("Inconsistent triangle orientation")

        # Flood the face graph through shared edges. A shared vertex alone cannot join surfaces.
        pairs = np.argsort(ids).reshape(-1, 2) // 3
        graph = csr_matrix((np.ones(len(pairs), dtype=bool), tuple(pairs.T)), shape=(len(faces), len(faces)))
        num_bodies, labels = connected_components(graph, directed=False)
        owners = np.full(len(self.vertices), -1, dtype=labels.dtype)
        owners[faces] = labels[:, None]
        if np.any(owners < 0) or np.any(owners[faces] != labels[:, None]):
            raise ValueError("Each vertex must belong to exactly one surface")

        # For each closed orientable surface, V - E + F = 2 - 2g and 2E = 3F.
        chi = np.bincount(owners) - np.bincount(labels) // 2
        if np.any(chi % 2) or np.any(chi > 2):
            raise ValueError("Invalid Euler characteristic for a closed orientable surface")
        return SurfaceTopology(int(num_bodies), int(num_bodies - chi.sum() // 2))

    def check_if_closed(self, bodies: int | None = None) -> bool:
        """Check closure, optionally requiring exactly the given number of surfaces."""
        if bodies is not None and (
            isinstance(bodies, bool) or not isinstance(bodies, (int, np.integer)) or bodies < 1
        ):
            raise ValueError("bodies must be a positive integer")
        try:
            topology = self.closed_topology()
        except (TypeError, ValueError):
            return False
        return bodies is None or topology.num_bodies == bodies

    def read_file(self,inp):
        if inp.endswith(".npz"):
            return self.process_dict(read_surface_file(inp))

        # Check extension and decide on mode
        units={}

        extension="json" if inp.endswith((".json.xz", ".json.gz")) else inp.split(".")[-1]
        if extension in ['grid']:
            mode='grid'
        elif extension in ['map']:
            mode='map'
        elif extension in ['json']:
            mode='json'
        else:
            raise Exception(f"Do not know how to handle file extension {extension}: {inp}")
        
        if mode in ['grid','map']:
            info=read_map_file(inp, mode=mode)
            info=self.process_dict(info)
        elif mode in ['json']:
            try:
                info = load_json_or_yaml(inp)
                try:
                    info=self.process_dict(info)
                except Exception as ex:
                    raise Exception(f"Problem in processing data obtained from {inp}: {ex}")
            except Exception as ex:
                raise Exception(f"Problem when processing {inp} as json: {ex}")
        else:
            raise Exception(f"Did not implement mode {mode}")
        return info

    def process_dict(self,info):
        #assert 'data_type' in info.keys(), f"Excpectyed key \'data_type\' in {inp}"
        faces=info['faces']
        vertices=info['vertices']
        length_units = info['length_units']
        metadata = info.get("meta", {})

        return dict(
            **{k: info[k] for k in ("grid_points_sha256", "triangles_sha256", "weights_sha256", "weight_type", "weights", "_weights") if k in info},
            vertices=vertices,
            length_units=length_units,
            meta={key: metadata[key] for key in SurfaceMetadata.model_fields if key in metadata},
            faces=faces,
        )

    def read_dat_file(self,inp):
        with open(inp,'r') as rd:
            lines=[l.strip() for l in rd.readlines()]
        
        # get the index of the esp
        lines_no=[ (i,l) for i,l in enumerate(lines) ]
        label_line=[ (i,l) for i,l in lines_no if l.startswith("LABELS") ]
        if len(label_line)!=1:
            raise Exception(f"Did not find label line in {inp}")
        label_no, label_line=label_line[0]
        esp_ind=[ i-1 for i,l in enumerate(label_line.split()) if l=='E(1)elst' ]
        if len(esp_ind)!=1:
            raise Exception()
        esp_ind=esp_ind[0]

        # get scalars
        end_line=[ (i,l) for i,l in lines_no if l=="END" ]
        if len(end_line)!=1:
            raise Exception()
        end_no, end_line=end_line[0]
        try:
            esp_lines=lines[label_no+1:end_no]
            esp_vals=[ line.split()[esp_ind] for line in esp_lines ]
            esp_vals=[ float(x) for x in esp_vals ]
            esp_vals=np.array(esp_vals)
        except Exception as e:
            raise Exception(f"{e}")
        
        # Check units
        end_line=[ (i,l) for i,l in lines_no if l.startswith("ENERGY-UNITS") ]
        if len(end_line)!=1:
            raise Exception()
        eng_unit=end_line[0][1].split()[1]
        if not 'ENERGY' in self.units.keys():
            self.units.update({'ENERGY':'kj/mol'})
        if self.units['ENERGY']!='kj/mol':
            raise Exception()
        if eng_unit != 'CM-1':
            raise Exception()
        return WAVENUMBER_TO_KJ_MOL * esp_vals
    
    @validate_call( config=ConfigDict(arbitrary_types_allowed=True) )
    def provide_scalars(self,scalars:mynpar, energy_units: str):
        new_map=interaction_map(inp=self , scalars=scalars, energy_units=energy_units)
        return new_map

class IsodensitySurface(TriangulatedSurface):
    """Electron densities evaluated at the vertices of a target contour."""

    values: mynpar
    density_units: Literal["e/bohr^3"] = "e/bohr^3"

    def process_dict(self, info):
        # Restore the density samples together with the inherited mesh fields.
        fields = super().process_dict(info)
        return {**fields, **{key: info[key] for key in ("values", "density_units") if key in info}}

    @model_validator(mode="after")
    def validate_density_samples(self):
        # Require a positive contour and one finite electron density at every vertex.
        target = self.meta.iso_density_value
        if target is None or not np.isfinite(target) or target <= 0:
            raise ValueError("Expected a positive finite target isodensity")
        if self.values.shape != (len(self.vertices),) or not np.isfinite(self.values).all():
            raise ValueError("Expected one finite density value per surface vertex")
        return self

    def get_triangulated_surf(self):
        """Extract an independently mutable mesh with the same geometry and weights."""
        fields = dict(vertices=self.vertices.copy(), faces=self.faces.copy(), length_units=self.length_units,
                      meta=self.meta, weight_type=self.weight_type)
        if self.weights is not None:
            fields["weights"] = self.weights.copy()
        return TriangulatedSurface(**fields)


# Preserve imports and pickle lookup for the original mesh classes.
molecular_isodensity_grid = TriangulatedSurface
molecular_isodensity_grid_data = TriangulatedSurface
molecular_isodensity_grid_meta = SurfaceMetadata


LEGACY_STAT_FIELDS = {
    "abs_rel_avr": "absd",
    "rms_rel_avr": "rmsd",
    "p95_rel_mean": "p95_absd",
    "abs_blw_avr": "absd_blw",
    "abs_abv_avr": "absd_abv",
    "rmsd_below_mean": "rmsd_blw",
    "rmsd_above_mean": "rmsd_abv",
    "p95_abs_dev_below_mean": "p95_absd_blw",
    "p95_abs_dev_above_mean": "p95_absd_abv",
}


class statistical_indicators(myBaseModel):
    """Statistics over vertex values with optional nonnegative integration weights."""

    mean: float
    min: float
    max: float
    mind: float
    maxd: float
    abs: float
    rms: float
    absd: float
    rmsd: float
    p95_abs: float | None = None
    p95_absd: float | None = None
    abs_blw: float | None = None
    rms_blw: float | None = None
    p95_abs_blw: float | None = None
    absd_blw: float | None = None
    rmsd_blw: float | None = None
    p95_absd_blw: float | None = None
    abs_abv: float | None = None
    rms_abv: float | None = None
    p95_abs_abv: float | None = None
    absd_abv: float | None = None
    rmsd_abv: float | None = None
    p95_absd_abv: float | None = None

    def __init__(self, values=None, weights=None, **fields):
        # Keep the original scalars keyword for callers supplying sample values.
        if "scalars" in fields:
            if values is not None:
                raise ValueError("Supply values only once")
            values = fields.pop("scalars")
        # Accept statistics serialized by workers before the mean field was renamed.
        if values is None:
            if "rms_rel_avr" in fields:
                # Historical rms was centered; omitted raw summaries cannot be reconstructed.
                fields = fields.copy()
                if "avr" in fields:
                    fields.setdefault("mean", fields.pop("avr"))
                fields["mind"] = fields["min"] - fields["mean"]
                fields["maxd"] = fields["max"] - fields["mean"]
                fields["rms"] = np.hypot(fields["mean"], fields["rms_rel_avr"])
                for old, new in LEGACY_STAT_FIELDS.items():
                    if old in fields:
                        fields[new] = fields.pop(old)
                for obsolete in ("min_rel_avr", "max_rel_avr"):
                    fields.pop(obsolete, None)
            super().__init__(**fields)
            return

        # Validate scalar values and discard zero-weight vertices from the integration support.
        values = np.asarray(values, dtype=float)
        if values.ndim != 1 or not values.size or not np.isfinite(values).all():
            raise ValueError("Expected one finite ESP value per surface vertex")
        weighted = weights is not None
        weights = np.ones_like(values) if weights is None else np.asarray(weights, dtype=float)
        if weights.shape != values.shape or not np.isfinite(weights).all() or (weights < 0).any() or not weights.any():
            raise ValueError("Expected one finite nonnegative weight per value and positive total weight")
        # Extrema describe every sampled vertex, including zero-weight vertices.
        minimum, maximum = values.min(), values.max()
        positive = weights > 0
        values, weights = values[positive], weights[positive]

        # Weighted percentiles use the smallest deviation covering 95% of the area.
        def percentile(distances, area):
            if not weighted:
                return np.percentile(distances, 95, method="linear")
            order = np.argsort(distances)
            cumulative = np.cumsum(area[order])
            return distances[order[np.searchsorted(cumulative, 0.95 * cumulative[-1])]]

        mean = values[0] if np.all(values == values[0]) else np.average(values, weights=weights)
        deviations = values - mean

        # Summarize magnitudes and deviations using the area's own total weight.
        def summarize(samples, offsets, area, suffix):
            result = {}
            for magnitudes, names in ((np.abs(samples), ("abs", "rms", "p95_abs")),
                                      (np.abs(offsets), ("absd", "rmsd", "p95_absd"))):
                average, rms, p95 = names
                result[average + suffix] = np.average(magnitudes, weights=area)
                result[rms + suffix] = np.sqrt(np.average(magnitudes ** 2, weights=area))
                result[p95 + suffix] = percentile(magnitudes, area)
            return result

        # Equal-to-mean vertices participate only in the whole-map summary.
        summary = summarize(values, deviations, weights, "")
        for suffix, mask in (("_blw", deviations < 0), ("_abv", deviations > 0)):
            if mask.any():
                summary.update(summarize(values[mask], deviations[mask], weights[mask], suffix))
        super().__init__(mean=mean, min=minimum, max=maximum, mind=minimum - mean, maxd=maximum - mean, **summary)


class ESPValues(myBaseModel):
    """Values-only electrostatic map referencing an ordered triangular mesh."""

    grid_points_sha256: str
    triangles_sha256: str
    weights_sha256: str
    num_vertices: int
    energy_units: str
    charge_violation: float | None = None
    scalars: mynpar

    @model_validator(mode="after")
    def validate_vertex_values(self):
        # The compact payload must contain one finite energy for each referenced vertex.
        if self.scalars.shape != (self.num_vertices,) or not np.isfinite(self.scalars).all():
            raise ValueError("Expected one ESP value per surface vertex, with all values finite")
        return self


class interaction_map_data(TriangulatedSurface):
    scalars: mynpar 
    statistics: statistical_indicators | None = None
    charge_violation: float|None=None
    energy_units: str
    def __init__(self,*args,  **kwargs):
        try:
            super().__init__(*args, **kwargs)
            if self.scalars.shape != self.vertices[:,0].shape:
                raise Exception(f"Shapes of scalars and grid do not match : {self.scalars.shape}, {self.vertices.shape}")
        except ValidationError as val_ex:
            raise Exception(f"Pydantic error in {val_ex.title}:\nerrors={val_ex.errors()}")
class interaction_map(interaction_map_data):
        #if isinstance(self, interaction_map):
        #    if type(scalars)==type(None):
        #        scalars=info_dict['values']
        #    if type(scalars)==type(np.a_rray([])):
        #        scalars=scalars
        #    elif type(scalars)==str:
        #        scalars=read_dat_file(scalars)
        #        units.update({'ENERGY':'kj/mol'})
        #    if scalars.shape[0]!=grid_points.shape[0]:
        #        raise Exception(f"Sizes dont match: {scalars.shape[0]} {grid_points.shape[0]}\n{inp}")
        #    dic.update(dict(scalars=scalars))
    def __init__(self,inp, scalars:mynpar|None=None, energy_units:str|None=None, charge_violation: float|None=None):#, charge_violation=None):#length_units:str|None=None, charge_violation:int=None):
        """ If instance of class has been provided just load the old class,
        other type should be packed in the correct dictinoary type"""

        # Get things in dictionary shape
        if isinstance(inp, interaction_map):
            inp = inp.model_dump()
        elif isinstance(inp, TriangulatedSurface):
            # Share the ordered mesh arrays instead of serializing and parsing them for each map.
            inp = dict(vertices=inp.vertices, faces=inp.faces, length_units=inp.length_units,
                       meta=inp.meta, weight_type=inp.weight_type, weights=inp.weights)
        elif isinstance(inp, dict):
            pass
        elif isinstance(inp, str):
            inp = read_surface_file(inp)
        else:
            raise Exception(f"Unkown data type for input: {type(inp)}")

        # Process the dictionary    
        scalars_key='scalars'
        energy_units_key='energy_units'
        if scalars_key in inp.keys():
            assert scalars is None, f"Double definition of {scalars_key}"
            scalars=inp[scalars_key]
            del inp[scalars_key]
        if energy_units_key in inp.keys():
            assert energy_units is None, f"Double definition of {energy_units_key}"
            energy_units=inp[energy_units_key]
            del inp[energy_units_key]
        
        # Initialize class
        super().__init__(inp=inp, scalars=scalars, energy_units=energy_units, charge_violation=charge_violation)
    def to_values_file(self, path):
        """Write only surface references and per-vertex ESP to JSON or NPZ."""
        path = Path(path)
        data = ESPValues(grid_points_sha256=self.grid_points_sha256, triangles_sha256=self.triangles_sha256, weights_sha256=self.weights_sha256,
                    num_vertices=len(self.vertices), energy_units=self.energy_units,
                    charge_violation=self.charge_violation, scalars=self.scalars)
        write_surface_file(path, dict(data))
        return path

    @classmethod
    def from_values_file(cls, path, surface):
        """Attach values to the supplied grid after checking geometry and point count."""
        path = Path(path)
        if not isinstance(surface, TriangulatedSurface):
            surface = TriangulatedSurface(str(surface))
        return cls.from_values(read_surface_file(path), surface)

    @classmethod
    def from_values(cls, values, surface):
        """Bind an already decoded payload to its verified mesh."""
        data = ESPValues.model_validate(values)
        surface._verify_hashes(data.model_dump(include={"grid_points_sha256", "triangles_sha256", "weights_sha256"}))
        if data.num_vertices != len(surface.vertices):
            raise ValueError("Expected one ESP value per surface vertex")
        return cls(inp=surface, scalars=data.scalars, energy_units=data.energy_units,
                   charge_violation=data.charge_violation)

    def gen_statistical_indicators(self):
        self.statistics = statistical_indicators(values=self.scalars, weights=self.get_weights())
        return self.statistics.model_dump()
    @validate_call
    def to_file(self, onam: str|None, map_dir: bool=True, format:str='json'):
        """
        Prints current grid to esp-map
        """
        # defaults for output name
        if isinstance(onam, type(None)):
            if not isinstance(self.output_file, type(None)):
                onam=self.output_file
            else:
                onam='dummy'
        if format.lower() == "json" and onam.endswith(".json.xz"):
            self.to_values_file(onam)
            self.output_file = os.path.realpath(onam)
            return onam
        if format.lower() in ['json']:
            onam=onam.replace('.json','')+'.json'
            dump_content_to_file(self.model_dump(), onam)
        else:
            
            def make_line(xyz,eng):
                line_ls    = [ f"{x:.8f}" for x in xyz ]
                line_ls    += [ f"{eng:.6f}" ]
                return line_ls
            di=self.double_lines_di
            print_keys=['mol_nam','dens_type', 'iso-dens', 'units', 'sites', 'step_size', 'num_points','num_triangles']
            avail_keys=list(di.keys())

            lines=[]
            for p_k in print_keys:
                line=''
                if p_k in ['sites','units']:
                    if p_k in ['sites']:
                        line='\n'.join(self.sites)
                    if p_k in ['units']:
                        line="{:<15}  ".format("UNITS")+' '.join(list(self.units.values() ))
                elif p_k in avail_keys:
                    line+= '{:<15}  '.format(di[p_k]['str'])
                    if not p_k in self.dic:
                        raise Exception()
                    val=self.dic[p_k]
                    if type(val) in [int, str, float]:
                        line+=f"{val}"
                    elif type(val) in [ list ]:
                        line+=f"{' '.join(val)}"
                    elif type(val) in [dict ]:
                        line+=f"{' '.join( list(val.values() ) )}"
                    else:
                        raise Exception(f"{type(val)}")
                else:
                    raise Exception(f"Abort: {p_k}")
                if line!='':
                    lines.append(line+'\n')

            
            # Print data
            lines.append('BEGIN DATA\n')
            for i, coor in enumerate(self.grid_points):
                scalar=self.scalars[i]
                lines.append("   {:>12} {:>12} {:>12} {:>12}\n".format( *[f"{x:.8f}" for x in coor], f"{scalar:.8f}") )
            for i, triang in enumerate(self.triangles): # Dont forget to follow index convention
                lines.append("  {:>5} {:>5} {:>5}\n".format( *[f"{int(x)+1}" for x in triang ]) ) 
            lines.append('END DATA\n')

            # Write
            if type(onam)==str:
                pass
            elif type(onam)==type(None):
                onam='test.map'
            elif type(onam)==dict:
                if 'rank' in onam.keys():
                    rank=f"_{onam['rank']}"
                else:
                    rank=''
                if 'lead' in onam.keys():
                    lead=f"{onam['lead']}"
                else:
                    lead='ESP-MAP'

                if 'iso-dens' in onam.keys():
                    iso=f"_iso-{onam['iso-dens']}".strip('0').replace('.','p')
                elif type(self.meta.iso_density_value)!=type(None):
                    iso='_iso-'+f"{self.meta.iso_density_value}".strip('0').replace('.','p')
                else:
                    iso=''
                onam=f"{lead}{rank}{iso}.map"
            else:
                raise Exception()
            if map_dir:
                m_io.mkdir("maps", mode="ifnotexists")
                if os.path.dirname(onam)=="": 
                    onam="maps/"+os.path.basename(onam)
                else:
                    onam=os.path.dirname(onam)+"/maps/"+os.path.basename(onam)
            with open(onam, 'w') as wr:
                wr.writelines(lines)
        self.output_file=os.path.realpath(onam)
        print(f"Printed map to {onam}")
        return onam
# Subtraction of maps
class interaction_map(interaction_map):
    @validate_call
    def add_maps(self, ref_map:interaction_map, fac=1., fac_self=1.):

        def check_map_compability(map_0,map_1):
            # check grid points are the same
            assert map_0.vertices.shape==map_1.vertices.shape, f"Coordinates of maps do not have same shape"
            assert map_0.length_units == map_1.length_units, f"Length units between maps are different, but could implement conversion (TODO):\n{map_0.length_units}\n{map_1.length_units}"
            for trial_point, ref_point in zip(map_0.vertices, map_1.vertices):
                thres=1.e-8
                assert np.linalg.norm( trial_point-ref_point)<thres, f"Difference between points (L2 norm) larger than {thres}:\n{trial_point.tolist()}\n{ref_point.tolist()}"
            # assert energy units are the same
            assert map_0.energy_units.lower()==map_1.energy_units.lower(), f"Energy units between maps are different, but could implement convertsion (TODO):\n{map_0.energy_units}\n{map_1.energy_units}"
            return True

        # Check that both maps are compatible
        check_map_compability(self, ref_map)

        # Calculate the new scalars
        new_scalars=self.scalars*fac_self + fac*ref_map.scalars

        # Create new map with updated scalars
        cur_map_dic=self.model_dump()
        del cur_map_dic['scalars']
        new_map=interaction_map(inp=cur_map_dic, scalars=new_scalars)
        new_map.gen_statistical_indicators()

        return new_map
    @validate_call
    def sub(self, ref_map:interaction_map):
        return self.add_maps(ref_map, fac=-1)

class grid():
    input_file=None
    grid_points=None
    values=None
    triangles=None
    statistical_indicators=None
    output_file=None
    def __init__(self,inp=None):
        if type(None)==type(inp): # Start with empty object
            pass
        elif str==type(inp): # Read a file
            # Read file according to extension
            self.input_file=inp
            if inp.endswith('.map'):
                info_dict=read_map_file(inp).dic
                self.grid_points=info_dict['points']
                self.values=info_dict['values']
                self.triangles=info_dict['triangles']
            if inp.endswith('.grid'):
                info_dict=read_grid_file.dic
            else:
                raise Exception(f"Unkown extension of file \"{inp}\"")
    def gen_statistical_indicators(self):
        def get_rmse(vals):
            avr=np.average(vals)
            return np.sqrt( np.average ( (vals-avr)**2 ) )
        average = np.average(self.values)
        minimum     = np.min(self.values)
        maximum     = np.max(self.values)
        min_dev = minimum-average
        max_dev = maximum-average
        rmse    = get_rmse(self.values)
        pos_dev = [ x for x  in self.values if x>=average ]
        neg_dev = [ x for x in self.values if x<=average ]
        rmse_pos=get_rmse(pos_dev)
        rmse_neg=get_rmse(neg_dev)
        self.statistical_indicators={
            'average':average, 'minimum':minimum, 'maximum':maximum, 
            'min_dev':min_dev, 'max_dev':max_dev, 'rmse':rmse
        }
