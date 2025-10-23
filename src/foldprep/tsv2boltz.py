from pathlib import Path
from typing import Union

from foldprep.utils import read_tsv, get_entry_type
from foldprep.uniprotfetcher import UniprotFetcher

class BoltzConverter:    
    def run(self, tsv_file: Union[str, Path], workdir: Union[str, Path] = "."):
        """Convert TSV to Boltz FASTA inputs."""
        df = read_tsv(tsv_file)
        
        for item in df:
            item['entry_type'] = get_entry_type(item.get('entry'))
        
        print(df)
        #fetcher = UniprotFetcher()
        #results = fetcher.fetch_uniprot_sequences_batch(uniprot_ids)
        