#!/usr/bin/env python3

"""Filter an Ensembl GTF file using sequence IDs present in a formatted GFF file."""

import argparse
import gzip
import logging
import os
import tempfile
import time


CHRONLY_VALUES = ("y", "n")
REGION_FEATURES = {"chromosome", "region", "supercontig", "scaffold"}


def load_legacy_paths():
    try:
        import validannot_env  # pylint: disable=import-error
    except ImportError:
        return {}

    return {
        "gff3": getattr(validannot_env, "gff3_path", None),
        "gtf": getattr(validannot_env, "gtf_path", None),
        "log_dir": getattr(validannot_env, "log_path", None),
    }


def build_parser():
    parser = argparse.ArgumentParser(
        description="Build a GTF file containing only sequence IDs described in a formatted GFF3 file"
    )
    parser.add_argument("-o", "--organism", required=True, help="Ensembl organism name, for example Mus_musculus")
    parser.add_argument("-e", "--ensemblversion", required=True, help="Ensembl release number, for example 84")
    parser.add_argument(
        "-c",
        "--chronly",
        default="y",
        choices=CHRONLY_VALUES,
        help="Keep only regular chromosomes: y or n",
    )
    parser.add_argument("--input-gff", help="Input GFF3 file path, plain text or gzipped")
    parser.add_argument("--input-gtf", help="Input GTF file path, plain text or gzipped")
    parser.add_argument("--output-gtf", help="Output GTF file path")
    parser.add_argument("--output-root", help="Output directory for the generated GTF")
    parser.add_argument("--log-file", help="Optional log file path")
    parser.add_argument("-v", "--verbose", action="store_true", help="Increase logging verbosity")
    return parser


def configure_logging(verbose, log_file=None):
    level = logging.INFO if verbose else logging.WARNING
    handlers = [logging.StreamHandler()]

    if log_file:
        log_dir = os.path.dirname(log_file)
        if log_dir:
            os.makedirs(log_dir, exist_ok=True)
        handlers.append(logging.FileHandler(log_file))

    logging.basicConfig(level=level, format="%(asctime)s %(levelname)s %(message)s", handlers=handlers)


def resolve_log_file(args, legacy_paths):
    if args.log_file:
        return args.log_file

    legacy_log_dir = legacy_paths.get("log_dir")
    if legacy_log_dir:
        return os.path.join(legacy_log_dir, "select_ensembl_gtfid_from_gffid.log")

    return None


def first_existing_path(candidates):
    for path in candidates:
        if os.path.exists(path):
            return path
    return None


def resolve_input_gff(args, legacy_paths):
    if args.input_gff:
        return args.input_gff

    base_dir = legacy_paths.get("gff3") or os.path.join(os.getcwd(), "gff3")
    if args.chronly == "y":
        base_name = "only_chr_{0}_ens{1}_sgdb.gff".format(args.organism, args.ensemblversion)
    else:
        base_name = "{0}_ens{1}_sgdb.gff".format(args.organism, args.ensemblversion)

    found = first_existing_path([
        os.path.join(base_dir, base_name),
        os.path.join(base_dir, base_name + ".gz"),
    ])
    if found:
        return found

    raise FileNotFoundError("Input GFF3 file not found for {0}".format(base_name))


def resolve_input_gtf(args, legacy_paths):
    if args.input_gtf:
        return args.input_gtf

    base_dir = legacy_paths.get("gtf") or os.path.join(os.getcwd(), "gtf")
    base_name = "{0}_ens{1}.gtf".format(args.organism, args.ensemblversion)

    found = first_existing_path([
        os.path.join(base_dir, base_name),
        os.path.join(base_dir, base_name + ".gz"),
    ])
    if found:
        return found

    raise FileNotFoundError("Input GTF file not found for {0}".format(base_name))


def output_basename(input_gtf_path):
    name = os.path.basename(input_gtf_path)
    if name.endswith(".gz"):
        name = name[:-3]
    return name


def resolve_output_gtf(args, legacy_paths, input_gtf_path):
    if args.output_gtf:
        return args.output_gtf

    output_root = args.output_root or legacy_paths.get("gtf") or os.path.join(os.getcwd(), "gtf")
    prefix = "sgdb_only_chr_" if args.chronly == "y" else "sgdb_"
    return os.path.join(output_root, prefix + output_basename(input_gtf_path))


def open_text_maybe_gzip(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def collect_wanted_ids(gff_path, chromosome_only):
    wanted = []
    with open_text_maybe_gzip(gff_path) as handle:
        for line in handle:
            if chromosome_only == "y" and line.startswith("##sequence-region"):
                header_fields = line.strip().split()
                if len(header_fields) > 1:
                    seq_id = header_fields[1]
                    if "_" not in seq_id and "." not in seq_id:
                        wanted.append(seq_id)
                continue
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue

            seq_id = fields[0]
            feature = fields[2]

            if chromosome_only == "y":
                if feature == "chromosome" and "_" not in seq_id:
                    wanted.append(seq_id)
            elif feature in REGION_FEATURES:
                wanted.append(seq_id)

    logging.info("selected sequence list for %s : %s", gff_path, ",".join(wanted))
    return set(wanted)


def format_new_header(source_handle, chromosome_only):
    header_lines = []
    source_handle.seek(0)
    for line in source_handle:
        if line.startswith("#!genome-") or line.startswith("#!genebuild-"):
            header_lines.append(line)
    header_lines.append("#!modified by SGDB on the {0}\n".format(time.strftime("%Y-%m-%d")))
    if chromosome_only == "y":
        header_lines.append("#!regular chromosome only gtf file\n")
    else:
        header_lines.append("#!region or supercontig gtf file\n")
    source_handle.seek(0)
    return header_lines


def atomic_writer(destination):
    os.makedirs(os.path.dirname(destination), exist_ok=True)
    temp_fd, temp_path = tempfile.mkstemp(prefix=".tmp_", suffix=".gtf", dir=os.path.dirname(destination))
    os.close(temp_fd)
    return temp_path


def filter_gtf(input_gtf, output_gtf, wanted_ids, chromosome_only):
    temp_path = atomic_writer(output_gtf)

    try:
        with open_text_maybe_gzip(input_gtf) as source, open(temp_path, "w", encoding="utf-8") as destination:
            for line in format_new_header(source, chromosome_only):
                destination.write(line)

            for line in source:
                if line.startswith("#!"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 9:
                    continue
                if fields[0] in wanted_ids:
                    destination.write(line)

        os.replace(temp_path, output_gtf)
    except Exception:
        if os.path.exists(temp_path):
            os.remove(temp_path)
        raise


def main():
    parser = build_parser()
    args = parser.parse_args()
    legacy_paths = load_legacy_paths()
    configure_logging(args.verbose, resolve_log_file(args, legacy_paths))

    try:
        gff_path = resolve_input_gff(args, legacy_paths)
        gtf_path = resolve_input_gtf(args, legacy_paths)
        output_path = resolve_output_gtf(args, legacy_paths, gtf_path)

        wanted = collect_wanted_ids(gff_path, args.chronly)
        filter_gtf(gtf_path, output_path, wanted, args.chronly)
        print(output_path)
    except (FileNotFoundError, OSError, ValueError) as error:
        logging.error("GTF selection failed: %s", error)
        parser.exit(status=1, message="Error: {0}\n".format(error))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
