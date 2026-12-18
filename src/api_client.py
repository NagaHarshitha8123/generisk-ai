import logging
import requests
import json
import math
import re
from pathlib import Path
from typing import Any, Dict, Optional

from src.variant_workspace import clinical_evidence

LOGGER = logging.getLogger(__name__)
RSID = re.compile(r"rs[0-9]{1,16}", re.IGNORECASE)
MYVARIANT_SNV = re.compile(r"chr(?:[0-9]{1,2}|X|Y|M|MT):g\.[0-9]{1,9}[ACGT]>[ACGT]")
MOCK_DATA_DIR = Path(__file__).resolve().parents[1] / "mock_data"


def numeric_score(value: Any) -> Optional[float]:
    try:
        score = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return score if math.isfinite(score) else None


def first_numeric(value: Any) -> Optional[float]:
    if isinstance(value, list):
        return next((number for item in value if (number := numeric_score(item)) is not None), None)
    return numeric_score(value)


def dbnsfp_scores(record: dict) -> dict:
    scores = record.get("dbnsfp") or {}
    polyphen = scores.get("polyphen2") or {}
    return {
        "polyphen2_hdiv": first_numeric((polyphen.get("hdiv") or {}).get("score")),
        "polyphen2_hvar": first_numeric((polyphen.get("hvar") or {}).get("score")),
        "sift_score": first_numeric((scores.get("sift") or {}).get("score")),
    }


def extract_population_frequency(record: dict) -> Optional[float]:
    """Read overall gnomAD alternate-allele frequency, preferring exomes."""
    for source in ("gnomad_exome", "gnomad_genome"):
        population = record.get(source) or {}
        if not isinstance(population, dict):
            continue
        value = population.get("af")
        if isinstance(value, dict):
            value = value.get("af")
        frequency = numeric_score(value)
        if frequency is not None and 0 <= frequency <= 1:
            return frequency
    return None


class GeneticDataAPIClient:
    """
    Client to fetch genetic variant data from public APIs:
    - FAVOR API: Comprehensive functional annotation
    - MyVariant.info: Additional annotation and clinical data
    - Ensembl REST API: Genomic context and population data
    """

    def __init__(self):
        self.favor_base = "https://api.genohub.org/v1"
        self.myvariant_base = "https://myvariant.info/v1"
        self.ensembl_base = "https://rest.ensembl.org"
        self.timeout = 10
        
    def get_favor_data(self, rsid: str) -> Optional[Dict]:
        """
        Get variant annotation from FAVOR API using rsID
        
        Args:
            rsid: Variant rsID (e.g., 'rs429358')
            
        Returns:
            Dictionary with FAVOR annotation or None if failed
        """
        if not isinstance(rsid, str) or not RSID.fullmatch(rsid):
            return None
        try:
            url = f"{self.favor_base}/rsids/{rsid}"
            response = requests.get(url, timeout=self.timeout, allow_redirects=False)
            
            if response.status_code == 200:
                data = response.json()
                
                # FAVOR returns a list, usually with 1 variant
                if isinstance(data, list) and len(data) > 0:
                    # Take the first variant
                    variant = data[0]
                    
                    # Structure the response
                    result = {
                        "variant_id": rsid,
                        "source": "FAVOR",
                        "variant_vcf": variant.get('variant_vcf'),
                        "chromosome": variant.get('chromosome'),
                        "position": variant.get('position'),
                        "rsid": variant.get('rsid', rsid),
                        "gene": variant.get('genecode_comprehensive_info'),
                        "category": variant.get('genecode_comprehensive_category'),
                        "exonic_category": variant.get('genecode_comprehensive_exonic_category'),
                        "exonic_info": variant.get('genecode_comprehensive_exonic_info'),
                        "bravo_af": numeric_score(variant.get('bravo_af')),
                        "bravo_an": variant.get('bravo_an'),
                        "bravo_ac": variant.get('bravo_ac'),
                        "polyphen2_hdiv_score": numeric_score(variant.get('polyphen2_hdiv_score')),
                        "polyphen2_hvar_score": numeric_score(variant.get('polyphen2_hvar_score')),
                        "sift_score": numeric_score(variant.get('sift_score')),
                        "cadd_phred": numeric_score(variant.get('cadd_phred')),
                        "mutation_taster_score": variant.get('mutation_taster_score'),
                        "mutation_assessor_score": variant.get('mutation_assessor_score'),
                        "metasvm_pred": variant.get('metasvm_pred'),
                        "filter_status": variant.get('filter_status'),
                        "raw_data": variant
                    }
                    
                    return result
                
                return None
            
            elif response.status_code == 404:
                return None
            else:
                LOGGER.warning("FAVOR unavailable (HTTP %s)", response.status_code)
                return None
            
        except Exception as e:
            LOGGER.warning("FAVOR annotation failed (%s)", type(e).__name__)
            return None
    
    def get_myvariant_data(self, rsid: str) -> Optional[Dict]:
        """
        Get variant data from MyVariant.info API
        
        Args:
            rsid: Variant rsID (e.g., 'rs429358')
            
        Returns:
            Dictionary with variant data or None if failed
        """
        if not isinstance(rsid, str) or not (RSID.fullmatch(rsid) or MYVARIANT_SNV.fullmatch(rsid)):
            return None
        try:
            url = f"{self.myvariant_base}/variant/{rsid}"
            params = {
                "fields": "dbsnp,cadd,clinvar,dbnsfp,vcf,chrom,gnomad_exome.af.af,gnomad_genome.af.af"
            }
            
            response = requests.get(url, params=params, timeout=self.timeout, allow_redirects=False)
            
            if response.status_code == 404 and re.fullmatch(r"rs[0-9]+", rsid, re.IGNORECASE):
                response = requests.get(
                    f"{self.myvariant_base}/query",
                    params={**params, "q": f"dbsnp.rsid:{rsid}", "size": 2},
                    timeout=self.timeout,
                    allow_redirects=False,
                )
                hits = response.json().get("hits", []) if response.status_code == 200 else []
                if len(hits) != 1:
                    return None
                data = hits[0]
            elif response.status_code == 200:
                data = response.json()
            else:
                return None
            if isinstance(data, dict):
                
                # Parse and structure the data
                result = {
                    "variant_id": rsid,
                    "source": "MyVariant.info",
                    "gene": None,
                    "consequence": None,
                    "cadd_score": None,
                    "clinical_significance": None,
                    "diseases": [],
                    "allele_frequency": extract_population_frequency(data),
                    **dbnsfp_scores(data),
                }
                vcf = data.get("vcf") or {}
                clinvar = data.get("clinvar") or {}
                dbsnp = data.get("dbsnp") or {}
                if isinstance(dbsnp, dict) and isinstance(dbsnp.get("rsid"), str):
                    result["rsid"] = dbsnp["rsid"]
                if isinstance(vcf, dict) and isinstance(clinvar, dict):
                    chromosome = data.get("chrom") or clinvar.get("chrom")
                    result["allele_locus"] = {
                        "chromosome": chromosome,
                        "ref": vcf.get("ref") or clinvar.get("ref"),
                        "alt": vcf.get("alt") or clinvar.get("alt"),
                        "GRCh37": (clinvar.get("hg19") or {}).get("start") or vcf.get("position"),
                        "GRCh38": (clinvar.get("hg38") or {}).get("start"),
                    }
                
                # Extract gene name
                if 'cadd' in data:
                    cadd = data['cadd']
                    genes = cadd.get("gene") or []
                    if isinstance(genes, dict):
                        genes = [genes]
                    result["gene"] = next(
                        (gene["genename"] for gene in genes if isinstance(gene, dict) and gene.get("genename")),
                        None,
                    )
                    result['consequence'] = cadd.get('consequence', None)
                    result['cadd_score'] = first_numeric(cadd.get('phred'))
                
                # Extract clinical significance
                if 'clinvar' in data:
                    clinvar = data['clinvar']
                    result['clinical_significance'] = clinvar.get('clinical_significance', None)
                    reports = clinvar.get("rcv") or []
                    if isinstance(reports, dict):
                        reports = [reports]
                    result["clinical_reports"] = [
                        {
                            "significance": report.get("clinical_significance"),
                            "review": report.get("review_status"),
                        }
                        for report in reports if isinstance(report, dict)
                    ]
                    
                    # Get disease associations
                    conditions = clinvar.get('conditions', [])
                    if isinstance(conditions, list):
                        result['diseases'] = conditions
                    elif isinstance(conditions, dict):
                        result['diseases'] = [conditions.get('name', '')]
                
                return result
            
            return None
            
        except Exception as e:
            LOGGER.warning("MyVariant annotation failed (%s)", type(e).__name__)
            return None
    
    def query_gene_to_rsid(self, gene_symbol: str) -> Optional[str]:
        """
        Query MyVariant.info to find the most clinically relevant variant for a gene

        Args:
            gene_symbol: Gene symbol (e.g., 'APOE', 'BRCA1')

        Returns:
            rsID of the most relevant variant or None if not found
        """
        try:
            # First, try a simple predefined mapping for common genes
            GENE_MAPPING = {
                'APOE': 'rs429358',      # Alzheimer's disease risk
                'BRCA1': 'rs80357906',   # Breast cancer pathogenic
                'BRCA2': 'rs80359550',   # Breast cancer pathogenic
                'TP53': 'rs28934576',    # Li-Fraumeni syndrome
                'CFTR': 'rs113993960',   # Cystic fibrosis
                'HBB': 'rs334',          # Sickle cell disease
                'MTHFR': 'rs1801133',    # Folate metabolism
                'F5': 'rs6025',          # Factor V Leiden
                'HFE': 'rs1800562',      # Hemochromatosis
                'LDLR': 'rs28942080'     # Familial hypercholesterolemia
            }

            gene_upper = gene_symbol.strip().upper()
            if not re.fullmatch(r"[A-Z][A-Z0-9_-]{0,39}", gene_upper):
                return None
            if gene_upper in GENE_MAPPING:
                result = GENE_MAPPING[gene_upper]
                return result

            # If not in predefined list, try API query
            url = f"{self.myvariant_base}/query"
            params = {
                'q': f'cadd.gene.genename:{gene_upper}',
                'fields': 'dbsnp.rsid,clinvar.clinical_significance',
                'size': 20
            }

            response = requests.get(url, params=params, timeout=self.timeout, allow_redirects=False)

            if response.status_code == 200:
                data = response.json()
                hits = data.get('hits', [])

                if not hits:
                    return None

                # Priority: Pathogenic > Likely pathogenic > Other
                pathogenic_variants = []
                likely_pathogenic = []
                other_variants = []

                for hit in hits:
                    rsid = hit.get('dbsnp', {}).get('rsid')
                    if not isinstance(rsid, str) or not RSID.fullmatch(rsid):
                        continue

                    evidence = clinical_evidence((hit.get("clinvar") or {}).get("clinical_significance"))
                    if evidence["classification"] != "Reported pathogenic direction":
                        other_variants.append(rsid)
                    elif "pathogenic" in evidence["assertions"]:
                        pathogenic_variants.append(rsid)
                    else:
                        likely_pathogenic.append(rsid)

                # Return highest priority variant
                if pathogenic_variants:
                    result = pathogenic_variants[0]
                    return result
                elif likely_pathogenic:
                    result = likely_pathogenic[0]
                    return result
                elif other_variants:
                    result = other_variants[0]
                    return result
                return None
            else:
                LOGGER.warning("MyVariant gene query failed (HTTP %s)", response.status_code)
                return None

        except Exception as e:
            LOGGER.warning("MyVariant gene query failed (%s)", type(e).__name__)
            return None

    def get_ensembl_data(self, rsid: str) -> Optional[Dict]:
        """Get variant data from Ensembl REST API"""
        if not isinstance(rsid, str) or not RSID.fullmatch(rsid):
            return None
        try:
            url = f"{self.ensembl_base}/variation/human/{rsid}"
            # Ensembl requires proper headers for API access
            headers = {
                'Accept': 'application/json',
                'User-Agent': 'GeneRiskAI/2.0 (educational research)'
            }

            response = requests.get(url, headers=headers, timeout=self.timeout, allow_redirects=False)

            # Check for rate limiting (429 Too Many Requests)
            if response.status_code == 429:
                LOGGER.warning("Ensembl returned HTTP 429")
                return None

            if response.status_code == 200:
                data = response.json()

                result = {
                    "variant_id": rsid,
                    "source": "Ensembl",
                    "name": data.get('name'),
                    "var_class": data.get('var_class'),
                    "most_severe_consequence": data.get('most_severe_consequence'),
                    "clinical_significance": data.get('clinical_significance', []),
                    "evidence": data.get('evidence', []),
                    "synonyms": data.get('synonyms', []),
                    "MAF": data.get('MAF'),
                    "minor_allele": data.get('minor_allele'),
                    "mappings": [],
                    "raw_data": data
                }

                mappings = data.get('mappings', [])
                if mappings:
                    for mapping in mappings:
                        result['mappings'].append({
                            "chromosome": mapping.get('seq_region_name'),
                            "start": mapping.get('start'),
                            "end": mapping.get('end'),
                            "strand": mapping.get('strand'),
                            "allele_string": mapping.get('allele_string'),
                            "assembly": mapping.get('assembly_name'),
                            "location": mapping.get('location')
                        })

                return result

            elif response.status_code == 404:
                return None
            else:
                LOGGER.warning("Ensembl annotation failed (HTTP %s)", response.status_code)
                return None

        except Exception as e:
            LOGGER.warning("Ensembl annotation failed (%s)", type(e).__name__)
            return None
    


    
    def get_combined_data(self, rsid: str) -> Dict:
        """
        Get data from all APIs and combine
        
        Args:
            rsid: Variant rsID (e.g., 'rs429358')
            
        Returns:
            Dictionary with combined data from all sources
        """
        result = {
            "variant_id": rsid,
            "favor": None,
            "myvariant": None,
            "ensembl": None,
            "success": False
        }
        
        # Get FAVOR data (primary source)
        favor_data = self.get_favor_data(rsid)
        if favor_data:
            result['favor'] = favor_data
            result['success'] = True
        
        # Get MyVariant data (for clinical info)
        myvariant_data = self.get_myvariant_data(rsid)
        if myvariant_data:
            result['myvariant'] = myvariant_data
            result['success'] = True
        
        # Get Ensembl data (for genomic context)
        ensembl_data = self.get_ensembl_data(rsid)
        if ensembl_data:
            result['ensembl'] = ensembl_data
            result['success'] = True
        
        return result
    
    def load_mock_data(self, filename: str) -> Optional[Dict]:
        """
        Fallback: Load mock data if APIs fail
        
        Args:
            filename: Mock data filename in mock_data/ folder
            
        Returns:
            Dictionary with mock data or None if error
        """
        if not re.fullmatch(r"[A-Za-z0-9_-]+\.json", filename):
            return None
        try:
            with (MOCK_DATA_DIR / filename).open(encoding="utf-8") as f:
                return json.load(f)
        except (OSError, ValueError) as e:
            LOGGER.warning("Could not open bundled mock data (%s)", type(e).__name__)
            return None
