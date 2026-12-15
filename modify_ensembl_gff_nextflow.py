#!/usr/bin/env python3

"""Format a raw Ensembl GFF3 file into an SGDB-compatible GFF3 file."""

import argparse
import gzip
import logging
import os
import tempfile
import time


CHRONLY_VALUES = ("y", "n")
ATTRIBUTE_REPLACEMENTS = {
    "ID=chromosome:": "ID=",
    "ID=gene:": "ID=",
    "ID=transcript:": "ID=",
    "ID=CDS:": "ID=",
    "ID=supercontig:": "ID=",
    "ID=region:": "ID=",
    "Parent=gene:": "Parent=",
    "Parent=transcript:": "Parent=",
}


def load_legacy_paths():
    try:
        import validannot_env  # pylint: disable=import-error
    except ImportError:
        return {}

    return {
        "gff3": getattr(validannot_env, "gff3_path", None),
        "log_dir": getattr(validannot_env, "log_path", None),
    }


def build_parser():
    parser = argparse.ArgumentParser(
        description="Format a raw Ensembl GFF3 file into a usable SGDB-style GFF3 file"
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
    parser.add_argument("--input-gff", help="Input Ensembl GFF3 file, plain text or gzipped")
    parser.add_argument("--output-gff", help="Output SGDB GFF3 file path")
    parser.add_argument("--output-root", help="Output directory for the generated GFF3 file")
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
        return os.path.join(legacy_log_dir, "modify_ensembl_gff.log")

    return None


def resolve_default_input(args, legacy_paths):
    if args.input_gff:
        return args.input_gff

    base_dir = legacy_paths.get("gff3") or os.path.join(os.getcwd(), "gff3")
    gz_path = os.path.join(base_dir, "{0}_ens{1}.gff.gz".format(args.organism, args.ensemblversion))
    plain_path = gz_path[:-3]

    if os.path.exists(plain_path):
        return plain_path
    if os.path.exists(gz_path):
        return gz_path

    raise FileNotFoundError("Input GFF3 file not found: tried '{0}' and '{1}'".format(plain_path, gz_path))


def build_default_output_name(organism, version, chromosome_only):
    prefix = "only_chr_" if chromosome_only == "y" else ""
    return "{0}{1}_ens{2}_sgdb.gff".format(prefix, organism, version)


def resolve_output_path(args, legacy_paths):
    if args.output_gff:
        return args.output_gff

    output_root = args.output_root or legacy_paths.get("gff3") or os.path.join(os.getcwd(), "gff3")
    return os.path.join(output_root, build_default_output_name(args.organism, args.ensemblversion, args.chronly))


def open_text_maybe_gzip(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def atomic_writer(destination):
    os.makedirs(os.path.dirname(destination), exist_ok=True)
    temp_fd, temp_path = tempfile.mkstemp(prefix=".tmp_", suffix=".gff", dir=os.path.dirname(destination))
    os.close(temp_fd)
    return temp_path


def get_wanted_sequences(gff_path):
    wanted = []
    with open_text_maybe_gzip(gff_path) as handle:
        for line in handle:
            if line.startswith("##sequence-region"):
                header_fields = line.strip().split()
                if len(header_fields) > 1:
                    seq_id = header_fields[1]
                    if "_" not in seq_id and "." not in seq_id:
                        wanted.append(seq_id)
                continue
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            if fields[2] == "chromosome" and "_" not in fields[0]:
                wanted.append(fields[0])
    logging.info("chromosome list for %s : %s", gff_path, ",".join(wanted))
    return set(wanted)


def convert_ensemblgff_attributes(gff_fields):
    attributes = gff_fields[8].split(";")

    for index, attribute in enumerate(attributes):
        if attribute.startswith("ID=gene:") and (gff_fields[2].endswith("_gene") or gff_fields[2] == "RNA"):
            gff_fields[2] = "gene"
        for old_prefix, new_prefix in ATTRIBUTE_REPLACEMENTS.items():
            if attribute.startswith(old_prefix):
                attributes[index] = attribute.replace(old_prefix, new_prefix, 1)
                break

    gff_fields[8] = ";".join(attributes)
    return "\t".join(gff_fields)


def should_keep_feature(fields, wanted_sequences, chromosome_only):
    if len(fields) < 9:
        return False
    if fields[2] == "biological_region":
        return False
    if chromosome_only == "y":
        return fields[0] in wanted_sequences
    return True


def transform_gff(input_path, output_path, chromosome_only):
    wanted_sequences = get_wanted_sequences(input_path) if chromosome_only == "y" else set()
    temp_path = atomic_writer(output_path)

    try:
        with open_text_maybe_gzip(input_path) as source, open(temp_path, "w", encoding="utf-8") as destination:
            for line in source:
                if line.startswith("##gff-version"):
                    destination.write(line)
                    destination.write("##modified by SGDB on the {0}\n".format(time.strftime("%Y-%m-%d")))
                    if chromosome_only == "y":
                        destination.write("##regular chromosome only gff file\n")
                    continue

                if line.startswith("##sequence-region"):
                    if chromosome_only == "y":
                        header_fields = [field for field in line.strip().split(" ") if field]
                        if len(header_fields) > 1 and header_fields[1] in wanted_sequences:
                            destination.write(line)
                    else:
                        destination.write(line)
                    continue

                if line.startswith("#"):
                    continue

                fields = line.rstrip("\n").split("\t")
                if not should_keep_feature(fields, wanted_sequences, chromosome_only):
                    continue

                destination.write(convert_ensemblgff_attributes(fields) + "\n")

        os.replace(temp_path, output_path)
    except Exception:
        if os.path.exists(temp_path):
            os.remove(temp_path)
        raise

    if chromosome_only == "y":
        logging.info("Only chromosome Ensembl_sgdb gff3 file written. (%s)", output_path)
    else:
        logging.info("Ensembl_sgdb gff3 file written. (%s)", output_path)


def main():
    parser = build_parser()
    args = parser.parse_args()
    legacy_paths = load_legacy_paths()
    configure_logging(args.verbose, resolve_log_file(args, legacy_paths))

    try:
        input_path = resolve_default_input(args, legacy_paths)
        output_path = resolve_output_path(args, legacy_paths)
        logging.info("Parsing %s", input_path)
        transform_gff(input_path, output_path, args.chronly)
    except (FileNotFoundError, OSError, ValueError) as error:
        logging.error("GFF formatting failed: %s", error)
        parser.exit(status=1, message="Error: {0}\n".format(error))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
