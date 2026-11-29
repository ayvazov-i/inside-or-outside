"""Download UniProt location information for every protein in the cleaned PDB data.

Creates uniprot_locations.csv (columns: accession, subcellular_location, signal_peptide, transmembrane).
Only public UniProt IDs are sent to UniProt. It takes about 15 minutes (100 IDs per request).
You only need this if uniprot_locations.csv is missing.
"""
import io
import os
import pandas as pd
import requests

OUT = 'uniprot_locations.csv'

df = pd.read_csv('pdb_entry_summary.csv', encoding_errors='replace')
df = df.query('`Distinct Protein Entities` == 1 and `Distinct DNA Entities` == 0 and `Distinct RNA Entities` == 0')
df = df.dropna(subset=['uniprot_ids'])
df = df[~df['uniprot_ids'].str.contains(',')]
ids = sorted(df['uniprot_ids'].str.strip().unique())
print('Proteins to look up:', len(ids))

if os.path.exists(OUT):
    os.remove(OUT)

for start in range(0, len(ids), 100):
    query = ' OR '.join('accession:' + a for a in ids[start:start + 100])
    r = requests.get('https://rest.uniprot.org/uniprotkb/search',
                     params={'query': query, 'format': 'tsv', 'size': 500,
                             'fields': 'accession,cc_subcellular_location,ft_signal,ft_transmem'},
                     timeout=90)
    r.raise_for_status()
    batch = pd.read_csv(io.StringIO(r.text), sep='\t')
    batch.columns = ['accession', 'subcellular_location', 'signal_peptide', 'transmembrane']
    batch.to_csv(OUT, mode='a', header=not os.path.exists(OUT), index=False)
    print(f'{min(start + 100, len(ids))} / {len(ids)}')

print('Saved', OUT)
