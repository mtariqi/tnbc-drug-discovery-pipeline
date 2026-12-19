"""Search PubMed and produce an auditable screening queue for the TNBC synergy review."""
import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import time
from typing import TypedDict
from urllib.error import URLError
from urllib.parse import urlencode
from urllib.request import urlopen
import xml.etree.ElementTree as ET

from langchain_core.documents import Document
from langgraph.graph import END, START, StateGraph

BREAST = '(TNBC[tiab] OR triple negative breast[tiab] OR triple-negative breast[tiab])'
COMBO = '(drug combination*[tiab] OR drug synerg*[tiab] OR combination screen*[tiab] OR synergistic drug*[tiab])'
QUERIES = {
    'tnbc_screens': f'{BREAST} AND {COMBO}',
    'kinase_combinations': f'{BREAST} AND (kinase inhibitor*[tiab] OR tyrosine kinase*[tiab]) AND (synerg*[tiab] OR combination*[tiab])',
    'source_screens': '(ALMANAC[tiab] OR DrugComb[tiab] OR DREAM challenge[tiab] OR high-throughput screen*[tiab]) AND (cancer[tiab] OR oncology[tiab]) AND ' + COMBO,
    'transfer': COMBO + ' AND (external validation[tiab] OR generalization[tiab] OR generalisation[tiab] OR unseen[tiab] OR cross-dataset[tiab] OR data leakage[tiab])',
    'synergy_metrics': '(drug combination*[tiab] OR drug synerg*[tiab]) AND (Bliss[tiab] OR Loewe[tiab]) AND (ZIP[tiab] OR HSA[tiab] OR reference model*[tiab])',
    'dependencies': '(DepMap[tiab] OR CRISPR screen*[tiab] OR genetic dependenc*[tiab]) AND (drug combination*[tiab] OR drug synerg*[tiab] OR synthetic lethality[tiab]) AND (breast[tiab] OR kinase[tiab])',
    'prediction': COMBO + ' AND (cancer[tiab] OR tumor[tiab]) AND (graph neural network*[tiab] OR molecular fingerprint*[tiab] OR machine learning[tiab])',
}
class State(TypedDict):
    limit: int
    output: str
    searches: dict
    hits: dict
    documents: list


def request(endpoint, **params):
    url = f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}.fcgi?'
    for delay in (0.4, 2, 5):
        time.sleep(delay)
        try:
            with urlopen(url + urlencode(dict(tool='tnbc_synergy_review', **params)), timeout=20) as response:
                return response.read()
        except (URLError, TimeoutError) as error:
            last_error = error
    raise RuntimeError(f'NCBI {endpoint} failed') from last_error


def search(state):
    searches, hits = {}, {}
    for track, query in QUERIES.items():
        print(track, flush=True)
        raw = request('esearch', db='pubmed', term=query, retmode='json',
                      retmax=state['limit'], sort='relevance')
        data = json.loads(raw)['esearchresult']
        if data.get('errorlist'):
            print(data['errorlist'], flush=True)
        searches[track] = {'query': query, 'hits': int(data['count']),
                           'returned': len(data['idlist']), 'pmids': data['idlist'],
                           'translation': data.get('querytranslation', ''),
                           'warnings': data.get('warninglist', {}), 'errors': data.get('errorlist', {})}
        for pmid in data['idlist']:
            hits.setdefault(pmid, []).append(track)
    return {'searches': searches, 'hits': hits}


def fetch(state):
    ids = list(state['hits'])
    documents = []
    for offset in range(0, len(ids), 50):
        batch = ids[offset:offset + 50]
        tree = ET.fromstring(request('efetch', db='pubmed', id=','.join(batch), retmode='xml'))
        for record in tree.findall('./PubmedArticle'):
            pmid = record.findtext('./MedlineCitation/PMID')
            article = record.find('./MedlineCitation/Article')
            title = ''.join(article.find('ArticleTitle').itertext()) if article.find('ArticleTitle') is not None else ''
            journal = article.findtext('Journal/Title', '')
            year = article.findtext('Journal/JournalIssue/PubDate/Year', article.findtext('Journal/JournalIssue/PubDate/MedlineDate','')[:4])
            abstract = '\n'.join(''.join(part.itertext()) for part in article.findall('./Abstract/AbstractText'))
            doi = record.findtext("./PubmedData/ArticleIdList/ArticleId[@IdType='doi']", '')
            documents.append(Document(page_content=abstract, metadata={
                'year': year, 'journal': journal, 'pmid': pmid, 'title': title, 'doi': doi,
                'url': f'https://pubmed.ncbi.nlm.nih.gov/{pmid}/',
                'tracks': state['hits'][pmid],
            }))
    return {'documents': documents}


def export(state):
    folder = Path(state['output'])
    folder.mkdir(parents=True, exist_ok=True)
    returned = {doc.metadata['pmid'] for doc in state['documents']}
    log = {'run_utc': datetime.now(timezone.utc).isoformat(), 'database': 'PubMed',
           'sort': 'relevance', 'limit_per_track': state['limit'],
           'searches': state['searches'], 'unique_pmids': len(state['hits']),
           'fetched_articles': len(returned), 'unfetched_pmids': sorted(state['hits'].keys() - returned)}
    (folder / 'search_log.json').write_text(json.dumps(log, indent=2) + '\n', encoding='utf-8')
    with (folder / 'records.jsonl').open('w', encoding='utf-8') as records, (
            folder / 'screening_queue.tsv').open('w', encoding='utf-8', newline='') as queue:
        writer = csv.writer(queue, delimiter=chr(9))
        writer.writerow(['pmid', 'doi', 'title', 'tracks', 'source', 'abstract_available',
                         'decision', 'exclusion_reason', 'evidence_type', 'original_study', 'assay_id', 'cell_lines', 'endpoint', 'split', 'almanac_overlap', 'independence_evidence', 'claim', 'source_locator','year','journal'])
        for doc in state['documents']:
            m = doc.metadata
            records.write(json.dumps({'abstract': doc.page_content, **m}, ensure_ascii=False) + '\n')
            writer.writerow([m['pmid'], m['doi'], m['title'], ','.join(m['tracks']), m['url'],
                             bool(doc.page_content), 'pending', *([''] * 11),m['year'],m['journal']])
    print(json.dumps({key: log[key] for key in ('unique_pmids', 'fetched_articles', 'unfetched_pmids')}))
    return {}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--limit', type=int, default=100, help='Maximum PubMed records per track')
    parser.add_argument('--output', default='results')
    args = parser.parse_args()
    if not 3 <= args.limit <= 10000:
        parser.error('--limit must be between 3 and 10000')
    if (Path(args.output)/'screening_queue.tsv').exists():
        parser.error('Existing screening queue protected. Choose a new --output directory.')
    graph = StateGraph(State)
    graph.add_node('search', search)
    graph.add_node('fetch', fetch)
    graph.add_node('export', export)
    graph.add_edge(START, 'search')
    graph.add_edge('search', 'fetch')
    graph.add_edge('fetch', 'export')
    graph.add_edge('export', END)
    graph.compile().invoke({'limit': args.limit, 'output': args.output})


if __name__ == '__main__':
    main()
