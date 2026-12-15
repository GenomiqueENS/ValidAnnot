#!/usr/bin/env python3

"""Retrieve fasta and annotation files from Ensembl FTP servers."""

import argparse
import logging
import os
import re
import tempfile
from contextlib import contextmanager
from ftplib import FTP, all_errors


ENSEMBL_TYPES = ("generic", "plants", "fungi", "metazoa", "bacteria", "protists")
FILE_TYPES = ("all", "gff3", "gtf", "dna_fasta", "cdna_fasta", "ncrna_fasta")
DOWNLOAD_ORDER = ("dna_fasta", "cdna_fasta", "ncrna_fasta", "gff3", "gtf")
FTP_BASE_DIRS = {
    "generic": "pub",
    "plants": "pub/plants",
    "metazoa": "pub/metazoa",
    "fungi": "pub/fungi",
    "protists": "pub/protists",
    "bacteria": "pub/bacteria",
}
DOWNLOAD_SPECS = {
    "gff3": {
        "remote_subdir": lambda organism: "gff3/{0}".format(organism.lower()),
        "remote_suffix": lambda version: "{0}.gff3.gz".format(version),
        "output_subdir": "gff3",
        "output_name": lambda organism, version: "{0}_ens{1}.gff.gz".format(organism, version),
    },
    "gtf": {
        "remote_subdir": lambda organism: "gtf/{0}".format(organism.lower()),
        "remote_suffix": lambda version: "{0}.gtf.gz".format(version),
        "output_subdir": "gtf",
        "output_name": lambda organism, version: "{0}_ens{1}.gtf.gz".format(organism, version),
    },
    "dna_fasta": {
        "remote_subdir": lambda organism: "fasta/{0}/dna".format(organism.lower()),
        "remote_suffix": lambda version: ".dna.toplevel.fa.gz",
        "output_subdir": "dna_fasta",
        "output_name": lambda organism, version: "{0}_ens{1}.fa.gz".format(organism, version),
    },
    "cdna_fasta": {
        "remote_subdir": lambda organism: "fasta/{0}/cdna".format(organism.lower()),
        "remote_suffix": lambda version: ".cdna.all.fa.gz",
        "output_subdir": "cdna_fasta",
        "output_name": lambda organism, version: "{0}_ens{1}_cdna.fa.gz".format(organism, version),
    },
    "ncrna_fasta": {
        "remote_subdir": lambda organism: "fasta/{0}/ncrna".format(organism.lower()),
        "remote_suffix": lambda version: ".ncrna.fa.gz",
        "output_subdir": "ncrna_fasta",
        "output_name": lambda organism, version: "{0}_ens{1}_ncrna.fa.gz".format(organism, version),
    },
}

# ftplib.all_errors is itself a tuple; flatten it once for safe use in except clauses.
FTP_EXCEPTIONS = tuple(
    error_cls
    for error_cls in all_errors
    if isinstance(error_cls, type) and issubclass(error_cls, BaseException)
)


def load_legacy_paths():
    try:
        import validannot_env  # pylint: disable=import-error
    except ImportError:
        return {}

    return {
        "gff3": getattr(validannot_env, "gff3_path", None),
        "gtf": getattr(validannot_env, "gtf_path", None),
        "dna_fasta": getattr(validannot_env, "dna_fasta_path", None),
        "cdna_fasta": getattr(validannot_env, "cdna_fasta_path", None),
        "ncrna_fasta": getattr(validannot_env, "ncrna_fasta_path", None),
        "log_dir": getattr(validannot_env, "log_path", None),
    }


def build_parser():
    parser = argparse.ArgumentParser(
        description="Retrieve gff3, gtf and fasta files from the Ensembl FTP databases"
    )
    parser.add_argument("-o", "--organism", required=True, help="Ensembl organism name, for example Mus_musculus")
    parser.add_argument("-e", "--ensemblversion", required=True, help="Ensembl release number, for example 84")
    parser.add_argument(
        "-t",
        "--type",
        default="generic",
        choices=ENSEMBL_TYPES,
        help="Ensembl collection type",
    )
    parser.add_argument(
        "-f",
        "--files",
        default="all",
        choices=FILE_TYPES,
        help="Resource type to download",
    )
    parser.add_argument(
        "--output-root",
        help="Root directory where gff3, gtf and fasta subdirectories will be created",
    )
    parser.add_argument(
        "--log-file",
        help="Optional log file path. By default logs are written to stderr only.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="List the remote files and target paths without downloading them",
    )
    parser.add_argument(
        "--ftp-timeout",
        type=int,
        default=120,
        help="FTP socket timeout in seconds (default: 120)",
    )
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
        return os.path.join(legacy_log_dir, "retrieve_ensembl.log")

    return None


def resolve_output_dir(file_type, args, legacy_paths):
    if args.output_root:
        return os.path.join(args.output_root, DOWNLOAD_SPECS[file_type]["output_subdir"])

    legacy_dir = legacy_paths.get(file_type)
    if legacy_dir:
        return legacy_dir

    return os.path.join(os.getcwd(), DOWNLOAD_SPECS[file_type]["output_subdir"])


def ensembl_host(collection_type):
    if collection_type == "generic":
        return "ftp.ensembl.org"
    return "ftp.ensemblgenomes.org"


def ftp_connect(host, timeout_seconds=120):
    ftp = FTP(host, timeout=timeout_seconds)
    ftp.login()
    logging.info(ftp.getwelcome())
    return ftp


@contextmanager
def ftp_working_directory(ftp, path):
    root = ftp.pwd()
    ftp.cwd(path)
    try:
        yield
    finally:
        ftp.cwd(root)


def list_remote_files(ftp):
    files = []
    ftp.retrlines("NLST", files.append)
    return files


def select_remote_file(files, suffix, remote_dir, organism=None, file_type=None):
    matches = [name for name in files if name.endswith(suffix)]

    if not matches and organism and file_type in ("gff3", "gtf"):
        pattern = re.compile(
            r"^{0}\.(.+)\.(\d+)\.{1}\.gz$".format(re.escape(organism), file_type),
            re.IGNORECASE,
        )
        partial_labels = {
            "abinitio", "chr", "chromosome", "contig", "nonchromosomal",
            "primary_assembly", "scaffold", "supercontig",
        }
        matches = []
        for name in files:
            match = pattern.fullmatch(name)
            if match and not partial_labels.intersection(match.group(1).lower().split(".")):
                matches.append(name)

        if len(matches) == 1:
            logging.warning(
                "No file ending with '%s' in '%s'; selected annotation file '%s' "
                "with a different version in its name",
                suffix, remote_dir, matches[0],
            )
        elif len(matches) > 1:
            raise RuntimeError(
                "Multiple full annotation candidates in remote directory '{0}': {1}".format(
                    remote_dir, ", ".join(sorted(matches))
                )
            )

    if not matches:
        raise FileNotFoundError(
            "No file ending with '{0}' found in remote directory '{1}'".format(suffix, remote_dir)
        )

    if len(matches) > 1:
        raise RuntimeError(
            "Multiple files ending with '{0}' found in remote directory '{1}': {2}".format(
                suffix, remote_dir, ", ".join(sorted(matches))
            )
        )

    return matches[0]


def download_file(ftp, remote_name, destination):
    os.makedirs(os.path.dirname(destination), exist_ok=True)
    temp_fd, temp_path = tempfile.mkstemp(prefix=".tmp_", suffix=".part", dir=os.path.dirname(destination))
    os.close(temp_fd)

    try:
        with open(temp_path, "wb") as handle:
            ftp.retrbinary("RETR {0}".format(remote_name), handle.write)
        os.replace(temp_path, destination)
    except Exception:
        if os.path.exists(temp_path):
            os.remove(temp_path)
        raise


def retrieve_resource(ftp, organism, version, collection_type, file_type, destination, dry_run=False):
    spec = DOWNLOAD_SPECS[file_type]
    release_dir = "release-{0}".format(version)
    remote_dir = os.path.join(
        FTP_BASE_DIRS[collection_type],
        release_dir,
        spec["remote_subdir"](organism),
    ).replace(os.sep, "/")
    remote_suffix = spec["remote_suffix"](version)

    with ftp_working_directory(ftp, remote_dir):
        logging.info("Remote directory: %s", ftp.pwd())
        remote_name = select_remote_file(
            list_remote_files(ftp), remote_suffix, remote_dir, organism, file_type
        )
        logging.info("Selected remote file: %s", remote_name)

        if dry_run:
            print("{0}\t{1}".format(remote_name, destination))
            return destination

        download_file(ftp, remote_name, destination)
        logging.info("Downloaded to %s", destination)
        print(destination)
        return destination


def requested_file_types(file_type):
    if file_type == "all":
        return list(DOWNLOAD_ORDER)
    return [file_type]


def destination_path(file_type, organism, version, output_dir):
    filename = DOWNLOAD_SPECS[file_type]["output_name"](organism, version)
    return os.path.join(output_dir, filename)


def main():
    parser = build_parser()
    args = parser.parse_args()
    legacy_paths = load_legacy_paths()
    configure_logging(args.verbose, resolve_log_file(args, legacy_paths))

    host = ensembl_host(args.type)
    targets = requested_file_types(args.files)
    ftp = None

    try:
        ftp = ftp_connect(host, args.ftp_timeout)
        for file_type in targets:
            output_dir = resolve_output_dir(file_type, args, legacy_paths)
            destination = destination_path(file_type, args.organism, args.ensemblversion, output_dir)
            retrieve_resource(
                ftp=ftp,
                organism=args.organism,
                version=args.ensemblversion,
                collection_type=args.type,
                file_type=file_type,
                destination=destination,
                dry_run=args.dry_run,
            )
    except (FileNotFoundError, RuntimeError, OSError) + FTP_EXCEPTIONS as error:
        logging.error("Retrieval failed: %s", error)
        parser.exit(status=1, message="Error: {0}\n".format(error))
    finally:
        if ftp is not None:
            try:
                ftp.quit()
            except all_errors:
                ftp.close()

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
