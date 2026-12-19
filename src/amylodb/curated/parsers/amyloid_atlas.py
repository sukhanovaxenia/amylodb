"""AmyloidAtlas parser."""

import csv
from typing import List

from ...lineage import origin, fingerprint
from .base import BaseParser
from ..models import AmyloidEntry
from ..utils.sequence import clean_value, parse_range, map_method_to_universal


class AmyloidAtlasParser(BaseParser):
    """Parser for AmyloidAtlas (TSV)."""
    
    def parse(self, filepath: str, **kwargs) -> List[AmyloidEntry]:
        digest = fingerprint(filepath)
        self.logger.info(f"Parsing {self.db_name} from {filepath}...")
        
        with open(filepath, 'r', encoding='utf-8') as f:
            reader = csv.DictReader(f, delimiter='\t')
            
            for idx, row in enumerate(reader):
                residues = clean_value(row.get('Residues_Ordered', ''))
                range_list = parse_range(residues)
                
                raw_method = clean_value(row.get('Method', ''))
                universal, evidence_type, weight, confidence = map_method_to_universal(raw_method)
                
                protein_name = clean_value(row.get('Protein', ''))
                notes = clean_value(row.get('Fibril_Origins', ''))
                
                for element, (start, end) in enumerate(range_list, 1):
                    entry = AmyloidEntry(
                        record_id=clean_value(row.get('PDB_ID', '')),
                        source_db="AmyloidAtlas",
                        protein_name=protein_name,
                        protein_family=self._infer_protein_family(protein_name),
                        region_start=start,
                        region_end=end,
                        pdb_id=clean_value(row.get('PDB_ID', '')),
                        raw_method=raw_method,
                        method_universal=universal,
                        evidence_type=evidence_type,
                        evidence_weight=weight,
                        confidence=confidence,
                        resolution=clean_value(row.get('Resolution_A', '')),
                        doi=clean_value(row.get('DOI_URL', '')).replace('https://doi.org/', ''),
                        reference=clean_value(row.get('Reference', '')),
                        notes=notes,
                        is_amyloid=True,
                        experimental_label='amyloid',
                        # AmyloidAtlas = cross-β fibril database
                        secondary_structure_class='cross_beta',
                        structure_type='fibril',
                        aggregate_type=self._infer_aggregate_type(notes),
                        pathogenicity=self._infer_pathogenicity("", "", notes),
                    )
                    
                    # Extract polymorph from notes
                    entry.polymorph_name = self._infer_polymorph_name(protein_name, notes)
                    
                    if entry.is_valid():
                        origin(entry,digest,idx+1,element,row.get('PDB_ID', ''),row.get('PDB_ID', ''),row.get('Residues_Ordered', ''))
                        self.entries.append(entry)
        
        self.log_result()
        return self.entries
