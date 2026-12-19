"""Audit an export and search its titles and abstracts locally."""
import argparse
import csv
import json
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('folder', type=Path)
parser.add_argument('--find', nargs='+', default=[], help='Match any quoted phrase')
args = parser.parse_args()
p = args.folder
log = json.loads((p/'search_log.json').read_text())
docs = [json.loads(line) for line in (p/'records.jsonl').read_text().splitlines()]
with (p/'screening_queue.tsv').open(encoding='utf-8',newline='') as f:
    queue = list(csv.DictReader(f, delimiter='\t'))
pmids = {x['pmid'] for x in docs}
expected = {i for track in log['searches'].values() for i in track['pmids']}
assert len(pmids) == len(docs) == len(queue) == log['fetched_articles']
assert {x['pmid'] for x in queue} == pmids
assert expected == pmids.union(log['unfetched_pmids'])
assert len(expected) == log['unique_pmids']
print('Unique, fetched, missing, abstracts, pending',len(expected),len(pmids),
      len(expected-pmids),sum(bool(x['abstract']) for x in docs),
      sum(x['decision']=='pending' for x in queue))
for name,track in log['searches'].items():
    print(name,track['returned'],'of',track['hits'],track.get('warnings'),track.get('errors'))
for d in docs:
    if any(term.casefold() in (d['title']+' '+d['abstract']).casefold() for term in args.find):
        print(d['pmid'], d['year'], d['title'], d['url'])
