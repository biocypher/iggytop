import logging

import pandas as pd
from biocypher import BioCypher

from .base_adapter import BaseAdapter
from .constants import REGISTRY_KEYS
from .utils import (
    download_iedb_receptor_exports,
    get_pmids_batch,
    harmonize_sequences,
    map_assay_ids_to_methods,
    normalize_table_strings,
)

logger = logging.getLogger(__name__)


class IEDBAdapter(BaseAdapter):
    """BioCypher adapter for the Immune Epitope Database `IEDB <https://www.iedb.org/>`_."""

    DB_URL = "https://www.iedb.org/database_export_v3.php"
    """IEDB export page; the TCR and BCR full exports are downloaded separately from `SITE_URL`."""
    SITE_URL = "https://www.iedb.org"
    """IEDB site root used to build the export download URLs."""
    DB_DIR = "iedb_latest"
    """Directory name for the downloaded database."""
    DB_NAME = "IEDB"
    """Name of the database."""
    available_receptors = ["TCR", "BCR"]
    """Receptor types available in IEDB."""

    def get_latest_release(self, bc: BioCypher) -> tuple[str, str]:
        """
        Retrieves the latest release of the IEDB database.

        Args:
            bc: An instance of the BioCypher class.

        Returns:
            Paths to the latest TCR and BCR release files.
        """
        self.set_metadata(version="v3", source_url=self.DB_URL)
        return download_iedb_receptor_exports(self.SITE_URL, self.cache_dir / self.DB_DIR)

    def read_table(
        self,
        bc: BioCypher,
        table_path: tuple[str, str],
        receptors: list[str],
        test: bool = False,
    ) -> pd.DataFrame:
        """
        Reads and processes the IEDB table from the downloaded database file.

        Args:
            bc: An instance of the BioCypher class.
            table_path: Paths to the TCR and BCR table files.
            receptors: List of receptor types to include in the table.
            test: If `True`, loads only a subset of the data for testing (default is False).

        Returns:
            A DataFrame containing the processed table data.

        Raises:
            FileNotFoundError: If the table file cannot be found.
        """
        tcr_table_path, bcr_table_path = table_path

        tcr_table = None
        bcr_table = None

        if "TCR" in receptors:
            # We use dtype=str to avoid DtypeWarning and optimize memory usage for large files.
            tcr_table = pd.read_csv(tcr_table_path, header=[0, 1], dtype=str, escapechar="\\")
            tcr_table.columns = tcr_table.columns.map(" ".join)
            tcr_table[REGISTRY_KEYS.CHAIN_1_TYPE_KEY] = REGISTRY_KEYS.TRA_KEY
            tcr_table[REGISTRY_KEYS.CHAIN_2_TYPE_KEY] = REGISTRY_KEYS.TRB_KEY

        if "BCR" in receptors:
            bcr_table = pd.read_csv(bcr_table_path, header=[0, 1], dtype=str, escapechar="\\")
            bcr_table.columns = bcr_table.columns.map(" ".join)
            bcr_table[REGISTRY_KEYS.CHAIN_1_TYPE_KEY] = REGISTRY_KEYS.IGH_KEY
            bcr_table[REGISTRY_KEYS.CHAIN_2_TYPE_KEY] = REGISTRY_KEYS.IGL_KEY

        # Combine tables that were loaded
        tables_to_concat = [t for t in [tcr_table, bcr_table] if t is not None]
        if not tables_to_concat:
            return pd.DataFrame()
        table = pd.concat(tables_to_concat, ignore_index=True)

        if test:
            table = table.sample(frac=0.01, random_state=42)
        table = normalize_table_strings(table)

        # We use the calculated values (since IEDB has been [revised](https://www.biorxiv.org/content/10.64898/2026.06.03.728549v1))
        #  as failure to obtain calculated data from curated fileds indicates some serius issues with the data.
        rename_cols = {
            "Epitope Name": REGISTRY_KEYS.EPITOPE_KEY,
            "Epitope IEDB IRI": REGISTRY_KEYS.EPITOPE_IEDB_ID_KEY,
            "Epitope Source Molecule": REGISTRY_KEYS.ANTIGEN_KEY,
            "Epitope Source Organism": REGISTRY_KEYS.ANTIGEN_ORGANISM_KEY,
            "Assay MHC Allele Names": REGISTRY_KEYS.MHC_GENE_1_KEY,
            "Chain 1 CDR3 Calculated": REGISTRY_KEYS.CHAIN_1_CDR3_KEY,
            "Chain 2 CDR3 Calculated": REGISTRY_KEYS.CHAIN_2_CDR3_KEY,
            "Chain 1 Junction Calculated": REGISTRY_KEYS.CHAIN_1_JUNCTION_AA_KEY,
            "Chain 2 Junction Calculated": REGISTRY_KEYS.CHAIN_2_JUNCTION_AA_KEY,
            "Chain 1 Calculated V Gene": REGISTRY_KEYS.CHAIN_1_V_GENE_KEY,
            "Chain 1 Calculated J Gene": REGISTRY_KEYS.CHAIN_1_J_GENE_KEY,
            "Chain 2 Calculated V Gene": REGISTRY_KEYS.CHAIN_2_V_GENE_KEY,
            "Chain 2 Calculated J Gene": REGISTRY_KEYS.CHAIN_2_J_GENE_KEY,
            "Chain 1 Organism IRI": REGISTRY_KEYS.CHAIN_1_ORGANISM_KEY,
            "Chain 2 Organism IRI": REGISTRY_KEYS.CHAIN_2_ORGANISM_KEY,
            REGISTRY_KEYS.CHAIN_1_TYPE_KEY: REGISTRY_KEYS.CHAIN_1_TYPE_KEY,
            REGISTRY_KEYS.CHAIN_2_TYPE_KEY: REGISTRY_KEYS.CHAIN_2_TYPE_KEY,
            "Reference IEDB IRI": REGISTRY_KEYS.PUBLICATION_KEY,
            "Assay IEDB IDs": "_assay_ids",
        }

        table = table.rename(columns=rename_cols)
        table = table[list(rename_cols.values())]

        # Assay method: the receptor export only tags each record with assay IDs;
        # the method lives in the assay record, fetched via the IEDB query-api.
        raw, category = map_assay_ids_to_methods(bc, table["_assay_ids"], source=self.DB_NAME)
        table[REGISTRY_KEYS.ASSAY_METHOD_RAW_KEY] = raw
        table[REGISTRY_KEYS.ASSAY_CATEGORY_KEY] = category
        table = table.drop(columns=["_assay_ids"])

        # IEDB's own export occasionally leaves a stray literal `"` in this field (e.g.
        # `Chlorobium chlorochromatii"`), which would otherwise corrupt BioCypher's
        # neo4j-admin-import CSV output.
        table[REGISTRY_KEYS.ANTIGEN_ORGANISM_KEY] = table[REGISTRY_KEYS.ANTIGEN_ORGANISM_KEY].str.replace('"', "", regex=False)

        # Extract iedb ID from the url
        table[REGISTRY_KEYS.EPITOPE_IEDB_ID_KEY] = "iedb:" + table[REGISTRY_KEYS.EPITOPE_IEDB_ID_KEY].str.extract(r"/epitope/(\d+)$")[0]

        # Preprocesses CDR3 sequences, epitope sequences, and gene names
        table_preprocessed = harmonize_sequences(bc, table)

        ref_urls = table_preprocessed[REGISTRY_KEYS.PUBLICATION_KEY].dropna().unique().tolist()
        ref_map = get_pmids_batch(bc, ref_urls)
        table_preprocessed[REGISTRY_KEYS.PUBLICATION_KEY] = table_preprocessed[REGISTRY_KEYS.PUBLICATION_KEY].replace(ref_map)

        return table_preprocessed

    def get_nodes(self):
        """Yield BioCypher nodes generated via OntoWeaver."""
        nodes, _ = self._get_ontoweaver_kg()
        yield from nodes

    def get_edges(self):
        """Yield BioCypher edges generated via OntoWeaver."""
        _, edges = self._get_ontoweaver_kg()
        yield from edges
