import requests
import logging
import time
from pathlib import Path
from typing import List, Dict, Optional, Union
from itertools import batched

class UniprotFetcher:
    def __init__(self, workdir: Union[str, Path] = "."):
        self.workdir = Path(workdir)
        self.session = requests.Session()
        self.session.headers.update({
            'User-Agent': 'foldprep (Python script for protein prediction input generation)'
        })
            
    def fetch_uniprot_sequences_batch(self, uniprot_ids: List[str], batch_size: int = 100) -> Dict[str, Optional[str]]:
        """Fetch multiple sequences using UniProt's batch API."""
        results = {}
        
        logging.info(f"Fetching {len(uniprot_ids)} UniProt sequences in batches...")
        
        for id in batched(uniprot_ids, batch_size):
            batch_results = self._fetch_batch(list(id))
            results.update(batch_results)
        
        return results
    
    def _fetch_batch(self, uniprot_ids: List[str]) -> Dict[str, Optional[str]]:
        """Fetch a single batch of sequences."""
        url = "https://rest.uniprot.org/uniprotkb/stream"
        
        query_parts = [f"accession:{uid}" for uid in uniprot_ids]
        params = {
            'query': ' OR '.join(query_parts),
            'format': 'fasta',
            'compressed': 'false'
        }
        
        max_retries = 3
        for attempt in range(max_retries):
            try:
                response = self.session.get(url, params=params, timeout=30)
                if response.status_code == 200:
                    batch_sequences = self._parse_fasta_batch(response.text)
                    
                    # Ensure all requested IDs are in results (even if None)
                    results = {}
                    for uniprot_id in uniprot_ids:
                        results[uniprot_id] = batch_sequences.get(uniprot_id)
                        if results[uniprot_id] is None:
                            logging.warning(f"UniProt sequence not found for {uniprot_id}")
                    
                    return results
                elif response.status_code == 429:  # Rate limited
                    wait_time = 2 ** attempt
                    logging.warning(f"Rate limited, waiting {wait_time} seconds...")
                    time.sleep(wait_time)
                    continue
                else:
                    logging.error(
                        f"Batch request failed with status {response.status_code}: "
                        f"{response.text[:200]}"
                    )
                    # Don't break immediately on non-429 errors - they might be transient
                    if attempt < max_retries - 1:
                        time.sleep(2 ** attempt)
                        continue
                    break
            except requests.RequestException as e:
                logging.error(f"Request error in batch (attempt {attempt + 1}): {e}")
                if attempt < max_retries - 1:
                    time.sleep(1)
        
        # Return dict with None values for all IDs if batch failed
        return {uniprot_id: None for uniprot_id in uniprot_ids}
    
    def _parse_fasta_batch(self, fasta_text: str) -> Dict[str, str]:
        """Parse FASTA text into dictionary of ID -> sequence."""
        sequences = {}
        current_id = None
        current_seq = []
        
        for line in fasta_text.strip().split('\n'):
            if line.startswith('>'):
                if current_id:
                    sequences[current_id] = ''.join(current_seq)
                # Extract UniProt ID from header (e.g., >sp|P12345|PROTEIN_NAME)
                header_parts = line.split('|')
                if len(header_parts) >= 2:
                    current_id = header_parts[1]
                else:
                    # Fallback: use first part after >
                    current_id = line[1:].split()[0]
                current_seq = []
            elif line.strip():  # Non-empty sequence line
                current_seq.append(line.strip())
        
        if current_id:
            sequences[current_id] = ''.join(current_seq)
        
        return sequences
    