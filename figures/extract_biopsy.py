"""Read GSE142025 files in place, preserve deposited normalized log2 read counts.
Set UKSRC to the parent of kidney_multiomics_public, or to that project itself.
Python 3.8+, NumPy and SciPy. Only data/biopsy_values.csv is written.
"""
from pathlib import Path
import csv, gzip, os, tarfile
from collections import Counter
import numpy as np
from scipy.stats import kruskal

def main():
    (Path(__file__).resolve().parent / 'data').mkdir(exist_ok=True)
    root = Path(os.environ.get('UKSRC','..'))
    if (root / 'kidney_multiomics_public').is_dir():
        root = root / 'kidney_multiomics_public'
    geo = root / 'data/raw/GEO_Validation'
    with (root / 'results/tables/geo_gse142025_validation_stats.csv').open(encoding='utf-8-sig') as f:
        ref = {r['gene_symbol']: r for r in csv.DictReader(f)}
    assert len(ref) == 16
    groups = ['Control', 'Early_DN', 'Advanced_DN']
    with gzip.open(geo / 'GSE142025_series_matrix.txt.gz', 'rt', encoding='utf-8') as f:
        for row in csv.reader(f, delimiter='\t'):
            if not row:
                continue
            if row[0] == '!Sample_geo_accession':
                ids = row[1:]
            if row[0] == '!Sample_characteristics_ch1' and row[1].startswith('group: '):
                labels = [x.split(': ', 1)[1] for x in row[1:]]
    assert len(ids) == len(set(ids)) == len(labels) == 36
    assert Counter(labels) == dict(zip(groups, [9, 6, 21]))
    vals = {}
    with tarfile.open(geo / 'GSE142025_RAW.tar', 'r') as tf:
        for member in tf:
            gsm = Path(member.name).name.split('_', 1)[0]
            if not member.isfile() or gsm not in ids:
                continue
            assert gsm not in vals
            vals[gsm] = {}
            with gzip.open(tf.extractfile(member), 'rt', encoding='utf-8') as f:
                for row in csv.reader(f, delimiter='\t'):
                    if row and row[0] in ref:
                        assert row[0] not in vals[gsm]
                        vals[gsm][row[0]] = row[1]
            assert set(vals[gsm]) == set(ref)
    assert set(vals) == set(ids)
    errors = []
    for gene, r in ref.items():
        a = [[float(vals[gsm][gene]) for gsm, label in zip(ids, labels) if label == g] for g in groups]
        calc = [np.mean(x) for x in a] + [kruskal(*a).pvalue]
        expected = [float(r[k]) for k in ['mean_Normal', 'mean_Early_DN', 'mean_Advanced_DN', 'pval_kruskal_3group']]
        errors.append(np.abs(np.subtract(calc, expected)))
    mx = np.max(errors, axis=0)
    assert max(mx) < 1e-12, mx
    out = Path(__file__).resolve().parent / 'data/biopsy_values.csv'
    out.parent.mkdir(exist_ok=True)
    with out.open('w', encoding='utf-8', newline='') as f:
        w = csv.writer(f)
        w.writerow(['gsm', 'group', *ref])
        for gsm, label in zip(ids, labels):
            w.writerow([gsm, label, *(vals[gsm][g] for g in ref)])
    print('Max absolute differences (Control, Early_DN, Advanced_DN, Kruskal-Wallis P):', mx)
    print('36 samples, 16 genes. Three-group BH q < 0.05:', sum(float(r['fdr_kruskal']) < .05 for r in ref.values()))

if __name__ == '__main__':
    main()
