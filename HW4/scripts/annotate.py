#!/usr/bin/env python3
"""Fetch auditable GRCh38 annotations; cache raw responses and build TSV exports."""
import argparse
import csv
import hashlib
import json
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
SOURCES = {}
PARAMS = {"canonical": 1, "mane": 1, "hgvs": 1, "numbers": 1,
          "protein": 1, "af_gnomadg": 1, "af_gnomade": 1}
QUERY = '''query($id: String!) {
  variant(variantId: $id, dataset: gnomad_r4) {
    variant_id
    exome { ac an af filters }
    genome { ac an af filters }
  }
}'''
# Ensembl's published consequence order (most to least severe).
SEVERITY = '''transcript_ablation splice_acceptor_variant splice_donor_variant
stop_gained frameshift_variant stop_lost start_lost transcript_amplification
feature_elongation feature_truncation inframe_insertion inframe_deletion
missense_variant protein_altering_variant splice_donor_5th_base_variant
splice_region_variant splice_donor_region_variant splice_polypyrimidine_tract_variant
incomplete_terminal_codon_variant start_retained_variant stop_retained_variant
synonymous_variant coding_sequence_variant mature_miRNA_variant 5_prime_UTR_variant
3_prime_UTR_variant non_coding_transcript_exon_variant intron_variant
NMD_transcript_variant non_coding_transcript_variant coding_transcript_variant
upstream_gene_variant downstream_gene_variant TFBS_ablation TFBS_amplification
TF_binding_site_variant regulatory_region_ablation regulatory_region_amplification
regulatory_region_variant intergenic_variant sequence_variant'''.split()
RANK = {term: i for i, term in enumerate(SEVERITY)}


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n")


def source(name):
    if name not in SOURCES:
        path = OUT / f'{name}.json'
        SOURCES[name] = json.loads(path.read_text()) if path.exists() else {}
    return SOURCES[name]


def fetch(name, key, url, params=None, payload=None):
    cache = source(name)
    if key in cache:
        cached = cache[key]
        errors = cached.get('errors', []) if isinstance(cached, dict) else []
        if not any(e.get('message') != 'Variant not found' for e in errors):
            return cached
    for attempt in range(5):
        try:
            r = requests.request("POST" if payload is not None else "GET", url,
                                 params=params, json=payload, timeout=180,
                                 headers={"Accept": "application/json"})
            r.raise_for_status()
            data = r.json()
            if isinstance(data, dict) and data.get("error"):
                raise ValueError(data)
            if isinstance(data, dict) and any(e.get('message') != 'Variant not found' for e in data.get('errors', [])):
                raise ValueError(data)
            cache[key] = data
            save(OUT / f'{name}.json', cache)
            time.sleep(0.4 if 'ncbi.nlm.nih.gov' in url else 1)
            return data
        except (requests.RequestException, ValueError):
            if attempt == 4:
                raise
            time.sleep(2 ** (attempt + 1))


def variants():
    rows = []
    for line in (ROOT / "student_10.vcf").read_text().splitlines():
        if line.startswith("#"):
            continue
        chrom, pos, rs, ref, alt, qual, filt, info = line.split("\t")
        assert ref in "ACGT" and alt in "ACGT" and len(ref) == len(alt) == 1
        rows.append(dict(chrom=chrom, pos=int(pos), original_id=rs, ref=ref,
                         alt=alt, variant_id=f"{chrom}-{pos}-{ref}-{alt}"))
    assert len(rows) == 50 and len({v['variant_id'] for v in rows}) == 50
    return rows


def download(rows):
    fetch('vep', 'ensembl_info.json', "https://rest.ensembl.org/info/data",
          {"content-type": "application/json"})
    # Small batches keep the complete transcript export without selecting one remotely.
    for start in range(0, len(rows), 10):
        batch = rows[start:start + 10]
        fetch('vep', f"vep_{start:02d}.json", "https://rest.ensembl.org/vep/human/region",
              payload={**PARAMS, "variants": [
                  f"{v['chrom']} {v['pos']} {v['original_id']} {v['ref']} {v['alt']} . . ."
                  for v in batch]})
        print(f"VEP {start + len(batch)}/50", flush=True)
    for i, v in enumerate(rows, 1):
        rs = v["original_id"]
        search = fetch('clinvar', f"{rs}_search.json",
                       "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                       {"db": "clinvar", "term": f"{rs}[All Fields]", "retmode": "json", "retmax": 100})
        assert int(search["esearchresult"]["count"]) <= 100
        ids = search["esearchresult"]["idlist"]
        if ids:
            fetch('clinvar', f"{rs}_summary.json",
                  "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                  {"db": "clinvar", "id": ",".join(ids), "retmode": "json"})
        fetch('gnomad', f"{v['variant_id']}.json",
              "https://gnomad.broadinstitute.org/api",
              payload={"query": QUERY, "variables": {"id": v["variant_id"]}})
        print(f"ClinVar + gnomAD {i}/50 {rs}", flush=True)
    # A second search by GRCh38 coordinates also finds records without an indexed rsID.
    for start in range(0, len(rows), 25):
        term = ' OR '.join(f"({v['chrom']}[chr] AND {v['pos']}[chrpos38])" for v in rows[start:start + 25])
        search = fetch('clinvar', f'coordinates_{start:02d}_search.json',
                       'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',
                       {'db': 'clinvar', 'term': term, 'retmode': 'json', 'retmax': 500})
        assert int(search['esearchresult']['count']) <= 500
        assert not search['esearchresult'].get('errorlist', {}).get('fieldsnotfound')
        ids = search['esearchresult']['idlist']
        if ids:
            fetch('clinvar', f'coordinates_{start:02d}_summary.json',
                  'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',
                  {'db': 'clinvar', 'id': ','.join(ids), 'retmode': 'json'})
    save(OUT / "settings.json", {
        "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
        "assembly": "GRCh38", "vep_endpoint": "https://rest.ensembl.org/vep/human/region",
        "vep_parameters": PARAMS, "vep_release": source('vep')['ensembl_info.json'],
        "transcripts": "All returned transcripts retained in vep.json",
        "selection_rule": "VEP severity first; ties: MANE Select, canonical, protein_coding, transcript_id lexicographically",
        "consequence_severity_order": SEVERITY,
        "consequence_order_source": "https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html",
        "gnomad_dataset": "gnomad_r4", "gnomad_query": QUERY,
        "clinvar_search": "rsID[All Fields] OR (chrom[chr] AND pos[chrpos38]); esummary; exact GRCh38 position/REF/ALT via canonical_spdi required",
        "input_sha256": hashlib.sha256((ROOT / 'student_10.vcf').read_bytes()).hexdigest(),
    })


def tsv(name, rows, fields=None):
    with (OUT / name).open("w") as f:
        writer = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def best_term(t):
    return min(t['consequence_terms'], key=lambda term: RANK[term])


def transcript_key(t):
    return (RANK[best_term(t)], not bool(t.get('mane_select')),
            not bool(t.get('canonical')), t.get('biotype') != 'protein_coding',
            t['transcript_id'])


def build(rows):
    settings_path = OUT / 'settings.json'
    settings = json.loads(settings_path.read_text())
    assert settings['input_sha256'] == hashlib.sha256((ROOT / 'student_10.vcf').read_bytes()).hexdigest()
    settings['consequence_severity_order'] = SEVERITY
    settings['consequence_order_source'] = 'https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html'
    save(settings_path, settings)
    vep = {}
    for key, batch in sorted(source('vep').items()):
        if not key.startswith('vep_'):
            continue
        for v in batch:
            assert v['assembly_name'] == 'GRCh38'
            key = v['input'].split()[2]
            assert key not in vep
            vep[key] = v
    assert len(vep) == len(rows)
    # Deduplicate records recovered by both coordinate and rsID searches.
    clinical = {}
    for key, response in sorted(source('clinvar').items()):
        if not key.endswith('_summary.json'):
            continue
        result = response['result']
        for uid in result['uids']:
            clinical[uid] = result[uid]
    exports, clinrows, gnomrows = [], [], []
    transcript_count = 0
    for v in rows:
        rs, key = v['original_id'], v['variant_id']
        annotation = vep[rs]
        assert annotation['start'] == v['pos'] and annotation['seq_region_name'] == v['chrom']
        assert annotation['allele_string'] == f"{v['ref']}/{v['alt']}"
        ts = annotation['transcript_consequences']
        assert all(t['variant_allele'] == v['alt'] for t in ts)
        chosen = min(ts, key=transcript_key)
        consequence = best_term(chosen)
        assert consequence == annotation['most_severe_consequence']
        transcript_count += len(ts)
        matches = []
        acc = {'21': 'NC_000021.9', '22': 'NC_000022.11'}[v['chrom']]
        spdi = f"{acc}:{v['pos']-1}:{v['ref']}:{v['alt']}"
        for record in clinical.values():
            if record['obj_type'] != 'single nucleotide variant':
                continue
            if any(a.get('canonical_spdi') == spdi for a in record['variation_set']):
                matches.append(record)
        classification = ';'.join(sorted({m['germline_classification']['description'] or 'Not provided' for m in matches})) or 'NA'
        c = dict(variant_id=key, original_id=rs, clinvar_present='yes' if matches else 'no',
                 clinvar_id=';'.join(sorted(m['uid'] for m in matches)) or 'NA',
                 clinvar_accession=';'.join(sorted(m['accession_version'] for m in matches)) or 'NA',
                 clinical_significance=classification,
                 review_status=';'.join(sorted({m['germline_classification']['review_status'] for m in matches})) or 'NA',
                 last_evaluated=';'.join(sorted({m['germline_classification']['last_evaluated'] for m in matches
                     if not m['germline_classification']['last_evaluated'].startswith('1/')})) or 'NA',
                 conditions=';'.join(sorted({t['trait_name'] for m in matches for t in m['germline_classification']['trait_set']})) or 'NA',
                 title=';'.join(m['title'] for m in matches) or 'NA',
                 canonical_spdi=spdi, matching_rule='exact canonical_spdi; GRCh38; zero-based SPDI position')
        clinrows.append(c)
        gdata = source('gnomad')[f'{key}.json']
        errors = gdata.get('errors', [])
        assert all(e['message'] == 'Variant not found' for e in errors), (key, errors)
        gvariant = gdata['data']['variant']
        if gvariant:
            assert gvariant['variant_id'] == key
        g = dict(variant_id=key, original_id=rs, dataset='gnomad_r4',
                 status='found' if gvariant else 'not_found')
        for mode in ('exome', 'genome'):
            d = (gvariant or {}).get(mode) or {}
            for metric in ('ac', 'an', 'af'):
                g[f'{mode}_{metric}'] = d.get(metric, 'NA')
            g[f'{mode}_filters'] = ';'.join(d['filters']) or 'PASS' if d else 'NA'
            if d and d['an']:
                assert abs(d['ac'] / d['an'] - d['af']) < 1e-10
        gnomrows.append(g)
        colocated = [x for x in annotation.get('colocated_variants', [])
                     if x['start'] == v['pos'] and v['alt'] in x.get('allele_string','').split('/')]
        rsids = sorted({x['id'] for x in colocated if x['id'].startswith('rs')})
        assert rs in rsids, (rs, rsids)
        exports.append(dict(**v, gene=chosen.get('gene_symbol', chosen['gene_id']),
            all_genes=';'.join(sorted({t.get('gene_symbol',t['gene_id']) for t in ts})),
            consequence=consequence, impact=chosen['impact'], transcript_id=chosen['transcript_id'],
            mane_select=chosen.get('mane_select','NA'), canonical=chosen.get('canonical',0),
            hgvsc=chosen.get('hgvsc','NA'), hgvsp=chosen.get('hgvsp','NA'),
            rsid=';'.join(rsids), gnomad_dataset=g['dataset'], gnomad_status=g['status'],
            gnomad_exome_af=g['exome_af'], gnomad_genome_af=g['genome_af'],
            clinvar_present=c['clinvar_present'], clinvar_id=c['clinvar_id'],
            clinvar_significance=classification, clinvar_review_status=c['review_status']))
    tsv('annotated_variants.tsv', exports)
    tsv('clinvar.tsv', clinrows)
    tsv('gnomad.tsv', gnomrows)
    transitions = sum({v['ref'],v['alt']} in ({'A','G'},{'C','T'}) for v in rows)
    stats = dict(records=len(rows), chromosomes=dict(Counter(v['chrom'] for v in rows)),
                 transitions=transitions, transversions=len(rows)-transitions,
                 ti_tv=transitions/(len(rows)-transitions),
                 consequences=dict(Counter(v['consequence'] for v in exports)),
                 clinvar_present=sum(v['clinvar_present']=='yes' for v in exports),
                 clinvar_classifications=dict(Counter(v['clinvar_significance'] for v in exports)),
                 gnomad_status=dict(Counter(v['gnomad_status'] for v in exports)),
                 transcript_annotations=transcript_count)
    print(json.dumps(stats, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--offline", action="store_true", help="Rebuild tables from saved responses")
    args = parser.parse_args()
    data = variants()
    if not args.offline:
        download(data)
    build(data)
