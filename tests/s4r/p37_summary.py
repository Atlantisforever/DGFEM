"""Summarize flex results without counting undefined relative errors as zero."""
import csv
from statistics import median
import sys


def summary(path):
    with open(path, newline='') as f:
        rows = [r for r in csv.DictReader(f) if r['case'].startswith('flex')]
    for field in ('U', 'S', 'Mises', 'PEEQ'):
        data = [r for r in rows if r['field'] == field]
        assert len(data) == len({r['case'] for r in data}) == 20
        valid = []
        for row in data:
            if float(row['peak_ab']) == 0:
                assert not row['error_pct']
                print(path,field,row['case'],'zero reference, absolute error',row['max_abs'])
            else:
                valid.append(float(row['error_pct']))
        print(path,field,len(valid),'median %',median(valid) if valid else 'undefined')


if __name__ == '__main__':
    for name in sys.argv[1:]:
        summary(name)
