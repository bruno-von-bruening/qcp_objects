"""Command-line interface for QCP objects."""

import argparse
import sys

from qcp_objects import __version__


def export_environment(arguments, command="qcp_objects EXPORT"):
    """Export the project and shared utilities through the common QCP parser."""
    from qcp_versioning.package_docu import main_parser

    return main_parser("qcp_objects", ("qcp_global_utils",), argv=arguments, command=command)


def main(argv=None):
    args = list(sys.argv[1:] if argv is None else argv)
    parser = argparse.ArgumentParser(description="Work with electrostatic potential maps.")
    commands = parser.add_subparsers(dest="command", required=True)

    esp = commands.add_parser("ESP", help="Compare two electrostatic potential maps.")
    esp.add_argument("--trial", required=True, help="Trial map")
    esp.add_argument("--ref", required=True, help="Reference map")

    dmp = commands.add_parser("DMP", help="Evaluate distributed multipoles on a grid.")
    dmp.add_argument("--mom", required=True, help="ORIENT .mom file or JSON multipoles")
    dmp.add_argument("--grid", required=True, help="CamCASP, ORIENT or JSON grid file")
    dmp.add_argument("--ranks", default="all_available", help="all_available, all or maxN")
    dmp.add_argument("-o", "--ofile", help="Output map filename")

    commands.add_parser("EXPORT", help="Export package versions and Conda dependency pins.")
    for target in (parser, esp, dmp):
        target.add_argument("--version", action="version", version=f"qcp_objects {__version__}")

    if not args:
        parser.print_help()
        return
    if not args[0].startswith("-"):
        args[0] = args[0].upper()
    # The shared exporter has its own parser, including help and validation.
    if args[0] == "EXPORT":
        return export_environment(args[1:], command=f"{parser.prog} EXPORT")

    options = parser.parse_args(args)
    if options.command == "ESP":
        from qcp_objects.operations.compare_esp import compare_esp

        compare_esp(options.trial, options.ref)
    elif options.command == "DMP":
        from qcp_objects.operations.calculate_esp_dmp import calculate_esp_dmp

        calculate_esp_dmp(multipoles=options.mom, grid=options.grid, ranks=options.ranks, ofile=options.ofile)
