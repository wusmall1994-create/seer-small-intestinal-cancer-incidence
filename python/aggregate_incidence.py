from pathlib import Path
from collections import Counter
import csv
import sys

source = Path(sys.argv[1])
target = Path(sys.argv[2])
for tag in ('11F','11R'):
    path, = source.glob(f'{tag}*.txt')
    observed = Counter()
    with path.open(encoding='utf-8-sig',newline='') as stream:
        rows = csv.DictReader(stream,delimiter='\t')
        with (target / f'{tag}_positive.csv').open('w',newline='') as flat:
            writer = csv.writer(flat)
            writer.writerow(('age','year','histology','site','count'))
            for row in rows:
                count = int(row['Count'])
                if count == 0:
                    continue
                age, year, code, site, _ = row.values()
                writer.writerow((int(age[:2]),int(year),int(code),site[:5],count))
                observed[int(code)] += count
    print(tag, sorted(observed.items()))
