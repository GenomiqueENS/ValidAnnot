#!/usr/bin/env python3

"""Build a compact annotation summary report from raw and filtered GFF/GTF files."""

import argparse
import gzip
import json
import os
from collections import Counter


def open_text_maybe_gzip(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt', encoding='utf-8')
    return open(path, 'r', encoding='utf-8')


def parse_attributes(field):
    attributes = {}
    if not field:
        return attributes

    for raw_item in field.strip().strip(';').split(';'):
        item = raw_item.strip()
        if not item:
            continue

        if '=' in item:
            key, value = item.split('=', 1)
        else:
            parts = item.split(None, 1)
            if len(parts) == 2:
                key, value = parts
            else:
                key, value = item, ''

        attributes[key.strip().lower()] = value.strip().strip('"')

    return attributes


def get_attribute(attributes, *names):
    for name in names:
        value = attributes.get(name.lower())
        if value:
            return value
    return ''


def is_gene_like_feature(feature):
    lowered = feature.lower()
    return feature == 'gene' or lowered.endswith('_gene') or feature == 'RNA'


def is_transcript_like_feature(feature):
    lowered = feature.lower()
    return feature == 'transcript' or 'transcript' in lowered or lowered.endswith('_rna')


def classify_feature(feature, attributes):
    transcript_id = get_attribute(attributes, 'transcript_id')

    if transcript_id:
        if is_gene_like_feature(feature):
            return 'transcript-like', 'gene-like feature carries transcript_id metadata'
        if is_transcript_like_feature(feature):
            return 'transcript-like', 'transcript-like feature carries transcript_id metadata'
        return 'transcript-like', 'metadata transcript_id forces transcript-like classification'

    if is_transcript_like_feature(feature):
        return 'transcript-like', 'feature name suggests transcript'

    if is_gene_like_feature(feature):
        return 'gene-like', 'feature name suggests gene'

    return 'other', 'feature is not gene-like nor transcript-like'


def parse_gff(path):
    seq_regions = set()
    seq_ids = set()
    feature_counts = Counter()
    seq_id_feature_counts = {}
    total_features = 0
    transcript_id_feature_counts = Counter()
    transcript_ids = set()
    transcript_id_total = 0
    gene_like_count = 0
    transcript_like_count = 0
    gene_like_feature_counts = Counter()
    transcript_like_feature_counts = Counter()
    gene_like_transcript_id_count = 0
    transcript_like_transcript_id_count = 0

    with open_text_maybe_gzip(path) as handle:
        for line in handle:
            if line.startswith('##sequence-region'):
                fields = line.strip().split()
                if len(fields) > 1:
                    seq_regions.add(fields[1])
                continue
            if line.startswith('#'):
                continue

            cols = line.rstrip('\n').split('\t')
            if len(cols) < 3:
                continue

            seq_id = cols[0]
            feature = cols[2]
            attributes = parse_attributes(cols[8] if len(cols) > 8 else '')
            transcript_id = get_attribute(attributes, 'transcript_id')

            seq_ids.add(seq_id)
            feature_counts[feature] += 1
            total_features += 1

            if seq_id not in seq_id_feature_counts:
                seq_id_feature_counts[seq_id] = Counter()
            seq_id_feature_counts[seq_id][feature] += 1

            if transcript_id:
                transcript_id_feature_counts[feature] += 1
                transcript_ids.add(transcript_id)
                transcript_id_total += 1

            feature_class, _ = classify_feature(feature, attributes)
            if feature_class == 'gene-like':
                gene_like_count += 1
                gene_like_feature_counts[feature] += 1
                if transcript_id:
                    gene_like_transcript_id_count += 1
            elif feature_class == 'transcript-like':
                transcript_like_count += 1
                transcript_like_feature_counts[feature] += 1
                if transcript_id:
                    transcript_like_transcript_id_count += 1

    suffix_gene_count = sum(count for feature, count in feature_counts.items() if feature.endswith('_gene'))

    return {
        'seq_regions': seq_regions,
        'seq_ids': seq_ids,
        'feature_counts': dict(feature_counts),
        'seq_id_feature_counts': {seq_id: dict(counter) for seq_id, counter in seq_id_feature_counts.items()},
        'total_features': total_features,
        'gene_count': feature_counts.get('gene', 0),
        'gene_like_count': gene_like_count,
        'transcript_count': transcript_like_count,
        'transcript_like_count': transcript_like_count,
        'suffix_gene_count': suffix_gene_count,
        'gene_like_feature_counts': dict(gene_like_feature_counts),
        'transcript_like_feature_counts': dict(transcript_like_feature_counts),
        'transcript_id_record_count': transcript_id_total,
        'transcript_id_unique_count': len(transcript_ids),
        'transcript_id_feature_counts': dict(transcript_id_feature_counts),
        'gene_like_transcript_id_count': gene_like_transcript_id_count,
        'transcript_like_transcript_id_count': transcript_like_transcript_id_count,
    }


def parse_gtf(path):
    seq_ids = set()
    feature_counts = Counter()
    total_features = 0

    with open_text_maybe_gzip(path) as handle:
        for line in handle:
            if line.startswith('#'):
                continue

            cols = line.rstrip('\n').split('\t')
            if len(cols) < 3:
                continue

            seq_id = cols[0]
            feature = cols[2]

            seq_ids.add(seq_id)
            feature_counts[feature] += 1
            total_features += 1

    return {
        'seq_ids': seq_ids,
        'feature_counts': dict(feature_counts),
        'total_features': total_features,
        'gene_count': feature_counts.get('gene', 0),
        'gene_like_count': feature_counts.get('gene', 0),
        'transcript_count': feature_counts.get('transcript', 0),
        'transcript_like_count': feature_counts.get('transcript', 0),
        'suffix_gene_count': 0,
    }


def class_from_features(feature_counts_by_seq_id, seq_id):
    feature_counts = feature_counts_by_seq_id.get(seq_id, {})
    if not feature_counts:
        return None

    lowered_features = {feature.lower() for feature in feature_counts}

    if 'region' in lowered_features:
        return 'region', 'feature=region observed for this seq_id'

    if 'scaffold' in lowered_features or 'supercontig' in lowered_features:
        return 'scaffold', 'feature=scaffold/supercontig observed for this seq_id'

    if 'chromosome' in lowered_features:
        return 'chromosome', 'feature=chromosome observed for this seq_id'

    return None


def classify_seq_id(seq_id, sequence_region_ids=None, feature_counts_by_seq_id=None):
    if feature_counts_by_seq_id is None:
        feature_counts_by_seq_id = {}

    class_from_feature = class_from_features(feature_counts_by_seq_id, seq_id)
    if class_from_feature is not None:
        return class_from_feature

    lowered = seq_id.lower()
    in_sequence_region = sequence_region_ids is not None and seq_id in sequence_region_ids

    if any(token in lowered for token in ('scaffold', 'contig', 'unlocalized', 'unplaced')):
        return 'scaffold', 'name contains scaffold/contig/unlocalized/unplaced'

    if any(token in lowered for token in ('region', 'supercontig', 'hap', 'patch', 'random')):
        return 'region', 'name contains region/supercontig/hap/patch/random'

    if in_sequence_region:
        return 'chromosome', 'listed in ##sequence-region metadata'

    if lowered.startswith('chr'):
        return 'chromosome', 'name starts with chr'

    return 'chromosome', 'default chromosome-like fallback'


def format_seq_entries(entries):
    lines = []
    lines.append('seq_id\tclass\trule')
    for entry in entries:
        lines.append('{0}\t{1}\t{2}'.format(entry['seq_id'], entry['class'], entry['rule']))
    return lines


def add_lines(lines, *items):
    for item in items:
        lines.append(item)


def add_kv_block(lines, title, rows):
    lines.append(title)
    lines.append('-' * len(title))
    for label, value in rows:
        lines.append('{0:<34} {1}'.format(label + ':', value))
    lines.append('')


def add_table(lines, title, headers, rows):
    lines.append(title)
    lines.append('-' * len(title))
    string_rows = [tuple(str(cell) for cell in row) for row in rows]
    widths = [len(header) for header in headers]

    for row in string_rows:
        for index, cell in enumerate(row):
            widths[index] = max(widths[index], len(cell))

    header_line = ' | '.join(header.ljust(widths[index]) for index, header in enumerate(headers))
    separator_line = '-+-'.join('-' * width for width in widths)
    lines.append(header_line)
    lines.append(separator_line)
    for row in string_rows:
        lines.append(' | '.join(row[index].ljust(widths[index]) for index in range(len(headers))))
    lines.append('')


def write_text_report(path, summary):
    lines = []
    add_lines(
        lines,
        'Annotation Summary Report',
        '=' * 25,
        '',
    )

    add_kv_block(
        lines,
        'Run context',
        [
            ('Organism', summary['organism']),
            ('Ensembl version', summary['ensembl_version']),
            ('chronly', summary['chronly']),
        ],
    )

    add_kv_block(
        lines,
        'GFF3 overview',
        [
            ('Raw features', summary['gff']['raw_total_features']),
            ('Filtered features', summary['gff']['filtered_total_features']),
            ('Raw gene count', summary['gff']['raw_gene_count']),
            ('Filtered gene count', summary['gff']['filtered_gene_count']),
            ('Raw gene-like count', summary['gff']['raw_gene_like_count']),
            ('Filtered gene-like count', summary['gff']['filtered_gene_like_count']),
            ('Raw transcript-like count', summary['gff']['raw_transcript_count']),
            ('Filtered transcript-like count', summary['gff']['filtered_transcript_count']),
            ('Raw sequence ids', summary['gff']['raw_seq_id_count']),
            ('Filtered sequence ids', summary['gff']['filtered_seq_id_count']),
            ('Excluded sequence ids', summary['gff']['excluded_seq_id_count']),
        ],
    )

    add_table(
        lines,
        'GFF3 gene count composition (feature == gene)',
        ('scope', 'feature', 'count'),
        [
            ('raw', 'gene', summary['gff']['raw_gene_count']),
            ('filtered', 'gene', summary['gff']['filtered_gene_count']),
        ],
    )

    add_table(
        lines,
        'GFF3 gene-like count composition (metadata-aware)',
        ('scope', 'feature', 'count'),
        [('raw', feature, count) for feature, count in summary['gff']['raw_gene_like_feature_counts']] +
        [('filtered', feature, count) for feature, count in summary['gff']['filtered_gene_like_feature_counts']],
    )

    add_table(
        lines,
        'GFF3 transcript count composition (metadata-aware)',
        ('scope', 'feature', 'count'),
        [('raw', feature, count) for feature, count in summary['gff']['raw_transcript_like_feature_counts']] +
        [('filtered', feature, count) for feature, count in summary['gff']['filtered_transcript_like_feature_counts']],
    )

    add_lines(
        lines,
        'Interpretation note',
        '-------------------',
        'Raw gene count and filtered gene count only include feature="gene".',
        'Gene-like count aggregates gene-like features (gene, *_gene, RNA) after transcript_id-aware reclassification.',
        'Transcript-like count aggregates transcript-oriented features after transcript_id-aware reclassification.',
        'A higher filtered gene count is possible when the filtered GFF normalizes or rewrites feature names toward "gene".',
        '',
    )

    add_table(
        lines,
        'GFF3 filtered sequence ids',
        ('seq_id', 'class', 'rule'),
        [(entry['seq_id'], entry['class'], entry['rule']) for entry in summary['gff']['filtered_seq_entries']],
    )

    add_table(
        lines,
        'GFF3 excluded sequence ids',
        ('seq_id', 'class', 'rule'),
        [(entry['seq_id'], entry['class'], entry['rule']) for entry in summary['gff']['excluded_seq_entries']],
    )

    add_kv_block(
        lines,
        'GFF3 transcript_id exploration',
        [
            ('Transcript_id-bearing records', summary['gff']['transcript_id_record_count']),
            ('Unique transcript_id values', summary['gff']['transcript_id_unique_count']),
            ('Gene-like records with transcript_id', summary['gff']['gene_like_transcript_id_count']),
            ('Transcript-like records with transcript_id', summary['gff']['transcript_like_transcript_id_count']),
        ],
    )

    add_table(
        lines,
        'GFF3 transcript_id-bearing records by feature',
        ('feature', 'count'),
        summary['gff']['transcript_id_feature_counts'],
    )

    add_kv_block(
        lines,
        'GTF overview',
        [
            ('Raw features', summary['gtf']['raw_total_features']),
            ('Filtered features', summary['gtf']['filtered_total_features']),
            ('Raw gene count', summary['gtf']['raw_gene_count']),
            ('Filtered gene count', summary['gtf']['filtered_gene_count']),
            ('Raw transcript count', summary['gtf']['raw_transcript_count']),
            ('Filtered transcript count', summary['gtf']['filtered_transcript_count']),
            ('Raw sequence ids', summary['gtf']['raw_seq_id_count']),
            ('Filtered sequence ids', summary['gtf']['filtered_seq_id_count']),
        ],
    )

    add_table(
        lines,
        'GTF filtered features',
        ('feature', 'count'),
        summary['gtf']['filtered_feature_counts'],
    )

    with open(path, 'w', encoding='utf-8') as handle:
        handle.write('\n'.join(lines) + '\n')


def main():
    parser = argparse.ArgumentParser(description='Create annotation summary report for ValidAnnot Nextflow outputs')
    parser.add_argument('--organism', required=True)
    parser.add_argument('--ensemblversion', required=True)
    parser.add_argument('--chronly', required=True, choices=('y', 'n'))
    parser.add_argument('--raw-gff', required=True)
    parser.add_argument('--filtered-gff', required=True)
    parser.add_argument('--raw-gtf', required=True)
    parser.add_argument('--filtered-gtf', required=True)
    parser.add_argument('--output-txt', required=True)
    parser.add_argument('--output-json', required=True)
    args = parser.parse_args()

    raw_gff = parse_gff(args.raw_gff)
    filtered_gff = parse_gff(args.filtered_gff)
    raw_gtf = parse_gtf(args.raw_gtf)
    filtered_gtf = parse_gtf(args.filtered_gtf)

    excluded_gtf_ids = sorted(raw_gtf['seq_ids'] - filtered_gtf['seq_ids'])

    raw_gff_ids = raw_gff['seq_regions'] if raw_gff['seq_regions'] else raw_gff['seq_ids']
    filtered_gff_ids = filtered_gff['seq_regions'] if filtered_gff['seq_regions'] else filtered_gff['seq_ids']
    excluded_gff_ids = sorted(raw_gff_ids - filtered_gff_ids)

    filtered_gff_entries = []
    for seq_id in sorted(filtered_gff_ids):
        seq_class, rule = classify_seq_id(
            seq_id,
            raw_gff['seq_regions'],
            filtered_gff['seq_id_feature_counts'],
        )
        filtered_gff_entries.append({'seq_id': seq_id, 'class': seq_class, 'rule': rule})

    excluded_gff_entries = []
    for seq_id in excluded_gff_ids:
        seq_class, rule = classify_seq_id(
            seq_id,
            raw_gff['seq_regions'],
            raw_gff['seq_id_feature_counts'],
        )
        excluded_gff_entries.append({'seq_id': seq_id, 'class': seq_class, 'rule': rule})

    gff_filtered_top = sorted(filtered_gff['feature_counts'].items(), key=lambda kv: kv[1], reverse=True)[:20]
    gtf_filtered_top = sorted(filtered_gtf['feature_counts'].items(), key=lambda kv: kv[1], reverse=True)[:20]

    summary = {
        'organism': args.organism,
        'ensembl_version': args.ensemblversion,
        'chronly': args.chronly,
        'gff': {
            'raw_total_features': raw_gff['total_features'],
            'filtered_total_features': filtered_gff['total_features'],
            'raw_gene_count': raw_gff['gene_count'],
            'filtered_gene_count': filtered_gff['gene_count'],
            'raw_gene_like_count': raw_gff['gene_like_count'],
            'filtered_gene_like_count': filtered_gff['gene_like_count'],
            'raw_suffix_gene_count': raw_gff['suffix_gene_count'],
            'filtered_suffix_gene_count': filtered_gff['suffix_gene_count'],
            'raw_transcript_count': raw_gff['transcript_count'],
            'filtered_transcript_count': filtered_gff['transcript_count'],
            'raw_seq_id_count': len(raw_gff_ids),
            'filtered_seq_id_count': len(filtered_gff_ids),
            'filtered_seq_entries': filtered_gff_entries,
            'excluded_seq_id_count': len(excluded_gff_ids),
            'excluded_seq_entries': excluded_gff_entries,
            'raw_feature_counts': raw_gff['feature_counts'],
            'filtered_feature_counts': sorted(filtered_gff['feature_counts'].items(), key=lambda kv: (-kv[1], kv[0])),
            'filtered_feature_counts_top': gff_filtered_top,
            'raw_gene_like_feature_counts': sorted(raw_gff['gene_like_feature_counts'].items(), key=lambda kv: (-kv[1], kv[0])),
            'filtered_gene_like_feature_counts': sorted(filtered_gff['gene_like_feature_counts'].items(), key=lambda kv: (-kv[1], kv[0])),
            'raw_transcript_like_feature_counts': sorted(raw_gff['transcript_like_feature_counts'].items(), key=lambda kv: (-kv[1], kv[0])),
            'filtered_transcript_like_feature_counts': sorted(filtered_gff['transcript_like_feature_counts'].items(), key=lambda kv: (-kv[1], kv[0])),
            'transcript_id_record_count': raw_gff['transcript_id_record_count'],
            'transcript_id_unique_count': raw_gff['transcript_id_unique_count'],
            'transcript_id_feature_counts': sorted(raw_gff['transcript_id_feature_counts'].items(), key=lambda kv: (-kv[1], kv[0])),
            'gene_like_transcript_id_count': raw_gff['gene_like_transcript_id_count'],
            'transcript_like_transcript_id_count': raw_gff['transcript_like_transcript_id_count'],
        },
        'gtf': {
            'raw_total_features': raw_gtf['total_features'],
            'filtered_total_features': filtered_gtf['total_features'],
            'raw_gene_count': raw_gtf['gene_count'],
            'filtered_gene_count': filtered_gtf['gene_count'],
            'raw_gene_like_count': raw_gtf['gene_like_count'],
            'filtered_gene_like_count': filtered_gtf['gene_like_count'],
            'raw_transcript_count': raw_gtf['transcript_count'],
            'filtered_transcript_count': filtered_gtf['transcript_count'],
            'raw_seq_id_count': len(raw_gtf['seq_ids']),
            'filtered_seq_id_count': len(filtered_gtf['seq_ids']),
            'raw_feature_counts': raw_gtf['feature_counts'],
            'filtered_feature_counts': sorted(filtered_gtf['feature_counts'].items(), key=lambda kv: (-kv[1], kv[0])),
            'filtered_feature_counts_top': gtf_filtered_top,
        },
    }

    os.makedirs(os.path.dirname(args.output_txt), exist_ok=True)
    os.makedirs(os.path.dirname(args.output_json), exist_ok=True)

    write_text_report(args.output_txt, summary)
    with open(args.output_json, 'w', encoding='utf-8') as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)

    print(args.output_txt)
    print(args.output_json)


if __name__ == '__main__':
    main()
