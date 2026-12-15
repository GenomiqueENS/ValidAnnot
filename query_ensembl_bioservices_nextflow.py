#!/usr/bin/env python3

"""Retrieve Ensembl BioMart annotations with a Nextflow-friendly CLI."""

import argparse
import importlib
import logging
import os
import sys
import tempfile
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode, urlparse
from urllib.request import Request, urlopen


TRANSCRIPT_ATTRIBUTES = [
    "ensembl_transcript_id",
    "chromosome_name",
    "transcript_start",
    "transcript_end",
    "strand",
    "transcription_start_site",
    "transcript_length",
    "transcript_biotype",
    "ensembl_gene_id",
    "start_position",
    "end_position",
    "external_gene_name",
    "description",
    "transcript_count",
]

GENE_ATTRIBUTES = [
    "ensembl_gene_id",
    "chromosome_name",
    "start_position",
    "end_position",
    "strand",
    "transcript_count",
    "external_gene_name",
    "description",
]

OUTPUT_COLUMNS = [
    "ID",
    "Chromosome/scaffold name",
    "Transcript start (bp)",
    "Transcript end (bp)",
    "Strand",
    "Transcription start site (TSS)",
    "Transcript length (including UTRs and CDS)",
    "Transcript type",
    "Gene stable ID",
    "Gene start (bp)",
    "Gene end (bp)",
    "Gene name",
    "Gene description",
    "Transcript count",
]

TRANSCRIPT_ONLY_COLUMNS = [
    "ID",
    "Chromosome/scaffold name",
    "Transcript start (bp)",
    "Transcript end (bp)",
    "Strand",
    "Transcription start site (TSS)",
    "Transcript length (including UTRs and CDS)",
    "Transcript type",
    "Gene stable ID",
]

GENE_ONLY_COLUMNS = [
    "ID",
    "Chromosome/scaffold name",
    "Strand",
    "Gene start (bp)",
    "Gene end (bp)",
    "Gene name",
    "Gene description",
    "Transcript count",
]

NA_VALUE = "NA"


def load_legacy_paths():
    try:
        import validannot_env  # pylint: disable=import-error
    except ImportError:
        return {}

    return {
        "biomart": getattr(validannot_env, "biomart_path", None),
        "log_dir": getattr(validannot_env, "log_path", None),
    }


def build_parser():
    parser = argparse.ArgumentParser(description="Retrieve biomart annotations from Ensembl gene database")
    parser.add_argument("-o", "--organism", required=True, help="Ensembl organism name, for example Mus_musculus")
    parser.add_argument("-e", "--ensemblversion", required=True, help="Ensembl version, for example 84")
    parser.add_argument(
        "-f",
        "--filenb",
        default="1",
        choices=("1", "2"),
        help="1 for merged gene+transcript file, 2 for separated files",
    )
    parser.add_argument("--host", default="www.ensembl.org", help="Ensembl host used by BioMart")
    parser.add_argument(
        "--engine",
        default="http",
        choices=("http", "bioservices"),
        help="BioMart backend engine. Default is direct HTTP (recommended).",
    )
    parser.add_argument(
        "--timeout",
        default=180,
        type=int,
        help="HTTP timeout in seconds for BioMart queries",
    )
    parser.add_argument("--output-root", help="Output directory for biomart files")
    parser.add_argument("--log-file", help="Optional log file path")
    parser.add_argument(
        "--bioservice-path",
        help="Optional directory containing custom bioservices dependencies to prepend to PYTHONPATH",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Increase output verbosity")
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
        return os.path.join(legacy_log_dir, "query_ensembl_bioservices.log")

    return None


def resolve_output_root(args, legacy_paths):
    if args.output_root:
        return args.output_root

    legacy_root = legacy_paths.get("biomart")
    if legacy_root:
        return legacy_root

    return os.path.join(os.getcwd(), "biomart")


def format_organism_name(organism):
    parts = organism.split("_")
    if len(parts) == 3:
        gender, species, other = parts
        return "{0}{1}{2}".format(gender[0].lower(), species[0].lower(), other.lower())
    if len(parts) == 2:
        gender, species = parts
        return "{0}{1}".format(gender[0].lower(), species.lower())
    raise ValueError("Invalid organism format '{0}', expected Genus_species or Genus_species_subspecies".format(organism))


def normalize_host(host):
    if host.startswith("http://") or host.startswith("https://"):
        parsed = urlparse(host)
        if not parsed.netloc:
            raise ValueError("Invalid host URL '{0}'".format(host))
        return "{0}://{1}".format(parsed.scheme, parsed.netloc)
    return "https://{0}".format(host)


def normalize_host_for_bioservices(host):
    if host.startswith("http://") or host.startswith("https://"):
        parsed = urlparse(host)
        if not parsed.netloc:
            raise ValueError("Invalid host URL '{0}'".format(host))
        return parsed.netloc
    return host


def martservice_url(host):
    return normalize_host(host).rstrip("/") + "/biomart/martservice"


def load_biomart_class(bioservice_path=None):
    if bioservice_path:
        bioservice_path = os.path.abspath(bioservice_path)
        if bioservice_path not in sys.path:
            sys.path.insert(0, bioservice_path)

    try:
        module = importlib.import_module("bioservices")
        return getattr(module, "BioMart")
    except (ImportError, AttributeError) as error:
        raise RuntimeError(
            "Unable to import bioservices.BioMart. Install bioservices or use --bioservice-path"
        ) from error


def http_request_text(url, timeout, data=None):
    headers = {
        "Accept": "text/plain, text/tab-separated-values;q=0.9, */*;q=0.1",
        "User-Agent": "ValidAnnot-Nextflow/1.0",
    }

    if data is None:
        request = Request(url, headers=headers)
    else:
        post_headers = dict(headers)
        post_headers["Content-Type"] = "application/x-www-form-urlencoded"
        request = Request(
            url,
            data=data,
            headers=post_headers,
            method="POST",
        )

    try:
        with urlopen(request, timeout=timeout) as response:
            payload = response.read()
        return payload.decode("utf-8", errors="replace")
    except (HTTPError, URLError, OSError) as error:
        raise RuntimeError("HTTP request failed for '{0}': {1}".format(url, error)) from error


def fetch_available_attributes_http(endpoint, dataset, timeout):
    url = "{0}?{1}".format(endpoint, urlencode({"type": "attributes", "dataset": dataset}))
    content = http_request_text(url, timeout)

    attributes = set()
    for raw_line in content.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        token = parts[0].strip() if parts else ""
        if token:
            attributes.add(token)

    if not attributes:
        raise RuntimeError("No BioMart attributes were returned for dataset '{0}'".format(dataset))

    return attributes


def build_biomart_query_xml(dataset, attributes, with_header):
    header_value = "1" if with_header else "0"
    attributes_xml = "".join('<Attribute name = "{0}" />'.format(attr) for attr in attributes)
    return (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<!DOCTYPE Query>'
        '<Query virtualSchemaName = "default" formatter = "TSV" header = "{0}" '
        'uniqueRows = "1" count = "" datasetConfigVersion = "0.6">'
        '<Dataset name = "{1}" interface = "default">{2}</Dataset>'
        "</Query>"
    ).format(header_value, dataset, attributes_xml)


def query_table_http(endpoint, dataset, attributes, with_header, timeout):
    xml_query = build_biomart_query_xml(dataset, attributes, with_header)
    payload = urlencode({"query": xml_query}).encode("utf-8")
    get_url = "{0}?{1}".format(endpoint, urlencode({"query": xml_query}))

    def is_html(payload_text):
        lowered = payload_text.lstrip().lower()
        return lowered.startswith("<html") or lowered.startswith("<!doctype html")

    last_error = None
    attempts = ["post", "get", "post", "get", "post"]

    for attempt in attempts:
        try:
            if attempt == "post":
                content = http_request_text(endpoint, timeout, data=payload)
            else:
                content = http_request_text(get_url, timeout)
        except RuntimeError as error:
            last_error = error
            continue

        if content.startswith("Query ERROR"):
            last_error = RuntimeError("BioMart query failed: {0}".format(content.strip()))
            continue

        if is_html(content):
            last_error = RuntimeError("BioMart returned an HTML page instead of TSV output")
            continue

        return content

    if last_error is not None:
        raise last_error
    raise RuntimeError("BioMart query failed for an unknown reason")


def atomic_write(path, content):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    temp_fd, temp_path = tempfile.mkstemp(prefix=".tmp_", suffix=".tsv", dir=os.path.dirname(path))
    os.close(temp_fd)

    try:
        with open(temp_path, "w", encoding="utf-8") as handle:
            handle.write(content)
        os.replace(temp_path, path)
    except Exception:
        if os.path.exists(temp_path):
            os.remove(temp_path)
        raise


def query_table(biomart_client, dataset, attributes, with_header):
    biomart_client.new_query()
    biomart_client.add_dataset_to_xml(dataset)
    for attr in attributes:
        biomart_client.add_attribute_to_xml(attr)

    xml_query = biomart_client.get_xml()
    xml_query = xml_query.replace('header = "0"', 'header = "1"' if with_header else 'header = "0"')
    xml_query = xml_query.replace('uniqueRows = "0"', 'uniqueRows = "1"')
    return biomart_client.query(xml_query)


def select_supported_attributes(requested, available_attributes, mandatory):
    selected = [name for name in requested if name in available_attributes]
    missing_mandatory = [name for name in mandatory if name not in selected]
    if missing_mandatory:
        raise RuntimeError(
            "Mandatory BioMart attribute(s) missing for dataset: {0}".format(", ".join(missing_mandatory))
        )
    return selected


def parse_tsv_without_header(content):
    rows = []
    for raw_line in content.splitlines():
        if not raw_line.strip():
            continue
        rows.append(raw_line.split("\t"))
    return rows


def row_to_dict(values, attributes):
    row = {}
    for index, attribute in enumerate(attributes):
        row[attribute] = values[index] if index < len(values) else ""
    return row


def safe_value(row, key, default=NA_VALUE):
    value = row.get(key, "")
    return value if value != "" else default


def transcript_row_values(row):
    return [
        safe_value(row, "ensembl_transcript_id"),
        safe_value(row, "chromosome_name"),
        safe_value(row, "transcript_start"),
        safe_value(row, "transcript_end"),
        safe_value(row, "strand"),
        safe_value(row, "transcription_start_site"),
        safe_value(row, "transcript_length"),
        safe_value(row, "transcript_biotype"),
        safe_value(row, "ensembl_gene_id"),
        safe_value(row, "start_position"),
        safe_value(row, "end_position"),
        safe_value(row, "external_gene_name"),
        safe_value(row, "description"),
        safe_value(row, "transcript_count"),
    ]


def gene_row_values(row):
    gene_id = safe_value(row, "ensembl_gene_id")
    return [
        gene_id,
        safe_value(row, "chromosome_name"),
        NA_VALUE,
        NA_VALUE,
        safe_value(row, "strand"),
        NA_VALUE,
        NA_VALUE,
        NA_VALUE,
        gene_id,
        safe_value(row, "start_position"),
        safe_value(row, "end_position"),
        safe_value(row, "external_gene_name"),
        safe_value(row, "description"),
        safe_value(row, "transcript_count"),
    ]


def format_transcript_output(raw_table, attributes):
    formatted_lines = ["\t".join(OUTPUT_COLUMNS)]
    for values in parse_tsv_without_header(raw_table):
        row = row_to_dict(values, attributes)
        formatted_lines.append("\t".join(transcript_row_values(row)))
    return "\n".join(formatted_lines) + "\n"


def format_gene_output(raw_table, attributes):
    formatted_lines = ["\t".join(OUTPUT_COLUMNS)]
    for values in parse_tsv_without_header(raw_table):
        row = row_to_dict(values, attributes)
        formatted_lines.append("\t".join(gene_row_values(row)))
    return "\n".join(formatted_lines) + "\n"


def format_gene_rows(raw_table, attributes):
    rows = []
    for values in parse_tsv_without_header(raw_table):
        row = row_to_dict(values, attributes)
        rows.append("\t".join(gene_row_values(row)))
    return rows


def format_transcript_only_output(raw_table, attributes):
    formatted_lines = ["\t".join(TRANSCRIPT_ONLY_COLUMNS)]
    for values in parse_tsv_without_header(raw_table):
        row = row_to_dict(values, attributes)
        formatted = [
            safe_value(row, "ensembl_transcript_id"),
            safe_value(row, "chromosome_name"),
            safe_value(row, "transcript_start"),
            safe_value(row, "transcript_end"),
            safe_value(row, "strand"),
            safe_value(row, "transcription_start_site"),
            safe_value(row, "transcript_length"),
            safe_value(row, "transcript_biotype"),
            safe_value(row, "ensembl_gene_id"),
        ]
        formatted_lines.append("\t".join(formatted))
    return "\n".join(formatted_lines) + "\n"


def format_gene_only_output(raw_table, attributes):
    formatted_lines = ["\t".join(GENE_ONLY_COLUMNS)]
    for values in parse_tsv_without_header(raw_table):
        row = row_to_dict(values, attributes)
        formatted = [
            safe_value(row, "ensembl_gene_id"),
            safe_value(row, "chromosome_name"),
            safe_value(row, "strand"),
            safe_value(row, "start_position"),
            safe_value(row, "end_position"),
            safe_value(row, "external_gene_name"),
            safe_value(row, "description"),
            safe_value(row, "transcript_count"),
        ]
        formatted_lines.append("\t".join(formatted))
    return "\n".join(formatted_lines) + "\n"


def main():
    parser = build_parser()
    args = parser.parse_args()
    legacy_paths = load_legacy_paths()
    configure_logging(args.verbose, resolve_log_file(args, legacy_paths))

    try:
        organism_short = format_organism_name(args.organism)
        if organism_short == "scerevisiae" and args.filenb == "1":
            logging.warning(
                "scerevisiae gene IDs are often similar to transcript IDs. filenb=2 may be more informative."
            )

        host = normalize_host(args.host)
        endpoint = martservice_url(args.host)
        output_root = resolve_output_root(args, legacy_paths)
        dataset = "{0}_gene_ensembl".format(organism_short)

        transcript_attrs = []
        gene_attrs = []
        transcript_table = ""
        gene_table = ""

        if args.engine == "bioservices":
            biomart_class = load_biomart_class(args.bioservice_path)
            service = biomart_class(verbose=False, host=normalize_host_for_bioservices(host))
            service.datasets("ENSEMBL_MART_ENSEMBL")

            available_attributes = set(service.attributes(dataset))
            transcript_attrs = select_supported_attributes(
                TRANSCRIPT_ATTRIBUTES,
                available_attributes,
                mandatory=("ensembl_transcript_id", "ensembl_gene_id"),
            )
            gene_attrs = select_supported_attributes(
                GENE_ATTRIBUTES,
                available_attributes,
                mandatory=("ensembl_gene_id",),
            )
            transcript_table = query_table(service, dataset, transcript_attrs, with_header=False)
            gene_table = query_table(service, dataset, gene_attrs, with_header=False)
        else:
            logging.info("Using direct HTTP BioMart endpoint: %s", endpoint)
            transcript_attrs = list(TRANSCRIPT_ATTRIBUTES)
            gene_attrs = list(GENE_ATTRIBUTES)
            transcript_table = query_table_http(
                endpoint,
                dataset,
                transcript_attrs,
                with_header=False,
                timeout=args.timeout,
            )
            gene_table = query_table_http(
                endpoint,
                dataset,
                gene_attrs,
                with_header=False,
                timeout=args.timeout,
            )

        basename = "{0}_ens{1}".format(organism_short, args.ensemblversion)
        transcript_content = format_transcript_output(transcript_table, transcript_attrs)

        if args.filenb == "2":
            transcript_path = os.path.join(output_root, basename + "_transcriptid.tsv")
            gene_path = os.path.join(output_root, basename + "_geneid.tsv")
            atomic_write(transcript_path, format_transcript_only_output(transcript_table, transcript_attrs))
            atomic_write(gene_path, format_gene_only_output(gene_table, gene_attrs))
            print(transcript_path)
            print(gene_path)
        else:
            merged_path = os.path.join(output_root, basename + ".tsv")
            merged_lines = transcript_content.rstrip("\n").splitlines()
            merged_lines.extend(format_gene_rows(gene_table, gene_attrs))
            atomic_write(merged_path, "\n".join(merged_lines) + "\n")
            print(merged_path)

    except (ValueError, OSError, RuntimeError) as error:
        logging.error("BioMart query failed: %s", error)
        parser.exit(status=1, message="Error: {0}\n".format(error))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
