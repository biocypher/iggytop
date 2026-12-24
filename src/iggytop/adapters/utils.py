"""This module contains utility functions for harmonizing data for iggytop"""

import gzip
import hashlib
import importlib.resources
import json
import os
import re
import shutil
import time
import zipfile
from datetime import datetime
from logging import getLogger
from pathlib import Path
from typing import List

import pandas as pd
import requests
import scirpy as ir
import tidytcells as tt
import yaml
from biocypher import APIRequest, BioCypher
from scirpy.io._datastructures import AirrCell

from .constants import REGISTRY_KEYS
from .mapping_utils import harmonize_assay_iedb, map_antigen_names, map_species_terms

_IG_LOCI = {"IGH", "IGL", "IGK"}
_MISSING_TOKENS = {"", "nan", "none", "null", "n.a.", "na", "n/a"}
_tt_warnings: set[str] = set()
_TT_LOG_PATH = os.path.join("biocypher-log", f"tt_warnings_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log")


def _flush_tt_warnings() -> None:
    """Write all collected tidytcells warnings to the run's log file."""
    if not _tt_warnings:
        return
    os.makedirs(os.path.dirname(_TT_LOG_PATH), exist_ok=True)
    with open(_TT_LOG_PATH, "w", encoding="utf-8") as fh:
        for msg in sorted(_tt_warnings):
            fh.write(msg + "\n")


def normalize_table_strings(table: pd.DataFrame) -> pd.DataFrame:
    """Normalize table values to strings or None only."""
    table = table.copy()

    for col in table.columns:
        series = table[col]
        ser = series.astype("string")
        mask = ser.str.strip().str.lower().isin(_MISSING_TOKENS)
        ser = ser.mask(mask, pd.NA)
        ser = ser.astype(object)
        table[col] = ser.where(~ser.isna(), None)

    return table


def _is_ig_locus(locus: str | None) -> bool:
    """Return True when a chain locus corresponds to BCR/IG chains."""
    if not isinstance(locus, str):
        return False
    return locus.strip().upper() in _IG_LOCI


def _set_up_config(output_format, cache_dir):
    # Load the base configuration
    with importlib.resources.open_text("iggytop.config", "biocypher_config.yaml") as file:
        config = yaml.safe_load(file)
    if output_format:
        # Check if the output format is allowed
        allowed_formats = ["airr", "networkx", "neo4j"]
        if output_format not in allowed_formats:
            raise ValueError(f"Invalid output_format: {output_format}. Allowed formats are: {allowed_formats}")
        # Modify the configuration
        if output_format == "neo4j" or output_format == "networkx":
            config["biocypher"]["offline"] = True

        config["biocypher"]["dbms"] = output_format

    # Save the modified configuration to the cache directory
    modified_config_path = os.path.join(cache_dir, "biocypher_config.yaml")
    with open(modified_config_path, "w") as file:
        yaml.safe_dump(config, file)

    return modified_config_path


def _set_up_schema(cache_dir):
    # Load the schema configuration
    schema_config_path = os.path.join(cache_dir, "schema_config.yaml")
    with importlib.resources.open_text("iggytop.config", "schema_config.yaml") as schema_file:
        with open(schema_config_path, "w") as cache_schema_file:
            cache_schema_file.write(schema_file.read())

    return schema_config_path


def get_file_checksum(file_path: str) -> str | None:
    """Calculates the SHA256 checksum of a file."""
    if not os.path.exists(file_path):
        return None
    sha256_hash = hashlib.sha256()
    with open(file_path, "rb") as f:
        for byte_block in iter(lambda: f.read(4096), b""):
            sha256_hash.update(byte_block)
    return sha256_hash.hexdigest()


# Request headers for source downloads. Some sources reject the default `python-requests/<version>` user agent
# that BioCypher/pooch send (McPAS-TCR resets the connection, IEDB answers 403), so we identify ourselves instead.
DOWNLOAD_HEADERS = {"User-Agent": "iggytop (https://github.com/biocypher/iggytop)"}


def download_file(url: str, dest_path: str | Path, max_age_days: int = 30, timeout: int = 120) -> Path:
    """
    Downloads `url` to `dest_path` with an explicit user agent, reusing a cached copy younger than `max_age_days`.

    Raises:
        FileNotFoundError: If the download fails or the server returns an empty body (IEDB/CEDAR answer
            unknown files with HTTP 200 and no content).
    """
    dest_path = Path(dest_path)
    if dest_path.exists() and dest_path.stat().st_size > 0:
        age_days = (datetime.now().timestamp() - dest_path.stat().st_mtime) / 86400
        if age_days < max_age_days:
            return dest_path

    dest_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest_path.with_name(dest_path.name + ".part")
    print(f"Downloading {url}")
    try:
        with requests.get(url, headers=DOWNLOAD_HEADERS, stream=True, timeout=timeout) as response:
            response.raise_for_status()
            with open(tmp_path, "wb") as f:
                for chunk in response.iter_content(chunk_size=1 << 16):
                    f.write(chunk)
    except requests.RequestException as e:
        tmp_path.unlink(missing_ok=True)
        raise FileNotFoundError(f"Failed to download {url}: {e}") from e

    if tmp_path.stat().st_size == 0:
        tmp_path.unlink(missing_ok=True)
        raise FileNotFoundError(f"Server returned an empty file for {url} (file may have been renamed or removed upstream)")

    tmp_path.replace(dest_path)
    return dest_path


def download_iedb_receptor_exports(base_url: str, dest_dir: str | Path, max_age_days: int = 30) -> tuple[str, str]:
    """
    Downloads and extracts the TCR and BCR full exports of an IEDB-style database (IEDB, CEDAR).

    Args:
        base_url: Site root, e.g. ``https://www.iedb.org``.
        dest_dir: Directory to store the zips and their extracted CSVs in.
        max_age_days: Re-download if the cached zip is older than this.

    Returns:
        Paths to the TCR and BCR CSV files.
    """
    dest_dir = Path(dest_dir)
    paths = []
    for receptor in ("tcr", "bcr"):
        fname = f"{receptor}_full"
        zip_path = download_file(f"{base_url}/downloader.php?file_name=doc/{fname}.zip", dest_dir / f"{fname}.zip", max_age_days)
        csv_path = dest_dir / f"{fname}.csv"
        if not csv_path.exists() or csv_path.stat().st_mtime < zip_path.stat().st_mtime:
            try:
                with zipfile.ZipFile(zip_path) as zf:
                    member = next((m for m in zf.namelist() if Path(m).name == csv_path.name), None)
                    if member is None:
                        raise FileNotFoundError(f"'{csv_path.name}' not found in {zip_path} (contents: {zf.namelist()})")
                    with zf.open(member) as src, open(csv_path, "wb") as dst:
                        shutil.copyfileobj(src, dst)
            except zipfile.BadZipFile as e:
                raise FileNotFoundError(f"Downloaded file {zip_path} is not a valid zip: {e}") from e
        paths.append(str(csv_path))
    return paths[0], paths[1]


def _process_epitope_sequence(seq: str | None) -> str | None:
    """Remove flanking residues in epitope sequences."""
    if seq is None:
        return None
    seq = str(seq)
    result = seq.split("+")[0]  # split_epitope_sequence
    result = result.upper()
    result = "".join(result.split())

    return result


def get_mhc_class(allele: str | None) -> str | None:
    """Find MHC class information from the MHC gene (allele) names.

    Args:
        allele: MHC allele name.

    Returns:
        MHC class (I or II) or None if not found.
    """
    if allele is None or not isinstance(allele, str):
        return None

    allele = allele.upper().strip()

    # If the allele is already exactly "I" or "II", return it
    if allele in ["I", "II", "1", "2"]:
        return "I" if allele in ["I", "1"] else "II"

    # Class II matches
    class_ii_indicators = [
        "HLA-DR",
        "HLA-DQ",
        "HLA-DP",
        "HLA-DM",
        "HLA-DO",
        "DRB",
        "DRA",
        "DQB",
        "DQA",
        "DPB",
        "DPA",
        "H-2A",
        "H-2E",
        "H2-A",
        "H2-E",
        "I-A",
        "I-E",
        "H2-IA",
        "H2-IE",
        "H-2IA",
        "H-2IE",
        "CLASS II",
        "MH2",
        "MHC2",
        "MHC-II",
        "CLASSII",
        "MHCII",
        "MHC II",
        "CD4",
        "DQ8",
        "DR3",
        "H-2G7",
    ]
    if any(x in allele for x in class_ii_indicators):
        return "II"

    # Class I matches
    class_i_indicators = [
        "HLA-A",
        "HLA-B",
        "HLA-C",
        "HLA-E",
        "HLA-F",
        "HLA-G",
        "DS-A",  # disulfide-stabilized single-chain HLA class I constructs (e.g. BATCAVE's "DS-A*02:01")
        "DS-B",
        "DS-C",
        "CD1",
        "MR1",
        "H-2K",
        "H-2D",
        "H-2L",
        "H-2B",
        "H-2Q",  # Added H-2B from list
        "H2-K",
        "H2-D",
        "H2-L",
        "H2-Q",
        "H2-B",
        "QA-",
        "QB-",
        "H2-M",
        "MAMU-A",
        "MAMU-B",
        "MAMU-I",
        "GAGA-BF",
        "CLASS I",
        "MH1",
        "MHC1",
        "MHC-I",
        "CLASSI",
        "MHCI",
        "MHC I",
        "CD8",
    ]
    if any(x in allele for x in class_i_indicators):
        return "I"

    # Generic hyphenated H-2 (Mouse) or HLA (Human) patterns if not already caught
    if any(x in allele for x in ["H-2", "H2", "HLA"]):
        return "I"

    return None


def get_tissue_source(tissue: str | None) -> str | None:
    """Standardize tissue source information while staying close to the original values. Could be improved

    Args:
        tissue: Original tissue source from database.

    Returns:
        Standardized tissue name or original value.
    """
    if tissue is None or not isinstance(tissue, str):
        return None
    return tissue.upper().strip()


def _process_mhc(gene: str, species: str | None, is_ig: bool = False) -> str | None:
    # this function is currently only used for human records, wait for tidytcells to support more species
    # tt currently only recognises HLA (see https://tidytcells.readthedocs.io/en/stable/generated/tidytcells.mh.html)
    if gene is None or species is None:
        return gene
    if "musculus" in species.lower() or "homo" in species.lower():
        result = tt.mh.standardize(
            symbol=gene,
            species=("musmusculus" if "musculus" in species.lower() else None),
            log_failures=False,
        )
        if not result.is_standardized:
            _tt_warnings.add(f"MH gene '{gene}' | species '{species}' | {result.error}")
        return result.symbol if result.is_standardized else gene
    return gene


def _process_gene(gene: str, species: str | None, is_ig: bool = False) -> str | None:
    species_tt = species.lower() if isinstance(species, str) else ""
    if gene is None or not ("musculus" in species_tt or "homo" in species_tt):
        return gene
    else:
        species_tt = (
            "musmusculus" if "musculus" in species_tt else None  # defaults to homosapiens and other species are not supported by tidytcells
        )
        if is_ig:
            result = tt.ig.standardize(symbol=gene, log_failures=False, enforce_functional=True)  # Only available for human
        else:
            result = tt.tr.standardize(symbol=gene, species=species_tt, log_failures=False, enforce_functional=True)
        if not result.is_standardized:
            _tt_warnings.add(f"{'IG' if is_ig else 'TR'} gene '{gene}' | species '{species}' | {result.error}")
        return result.symbol if result.is_standardized else gene


def _process_cdr3_to_junction(
    junction: str | None,
    cdr3: str | None,
    species: str | None,
    j_symbol: str | None,
    locus: str | None,
    is_igh: bool,
) -> tuple[str | None, str | None]:
    """Standardize input sequence to (cdr3, junction) using tidytcells alignment.

    Returns (cdr3, junction) where cdr3 excludes and junction includes the conserved
    flanking Cys/Phe-Trp residues. On failure, returns (original_input, attempted_fix).
    """
    if junction is not None and pd.notna(junction):
        return (cdr3, str(junction))
    if cdr3 is None:
        return (None, None)
    species_tt = "musmusculus" if isinstance(species, str) and "musculus" in species.lower() else None
    resolved_locus = locus if isinstance(locus, str) else "IGH" if is_igh else "TR"
    try:
        result = tt.junction.standardize(
            cdr3,
            locus=resolved_locus,
            species=species_tt,
            j_symbol=j_symbol,
            log_failures=False,
        )
    except ValueError as e:
        # j_symbol incompatible with locus (e.g. TRGJ2 for TRA)
        _tt_warnings.add(f"CDR3 '{cdr3}' | J '{j_symbol}' | locus '{resolved_locus}' | {e}")
        result = tt.junction.standardize(
            cdr3,
            locus=resolved_locus,
            species=species_tt,
            log_failures=False,
        )
        return (result.cdr3, result.junction) if result.is_standardized else (cdr3, result.attempted_fix)
    if result.is_standardized:
        return (result.cdr3, result.junction)
    if j_symbol is not None:
        _tt_warnings.add(f"CDR3 '{cdr3}' | J '{j_symbol}' | species '{species_tt}' | {result.error}")
        result = tt.junction.standardize(
            cdr3,
            locus=resolved_locus,
            species=species_tt,
            log_failures=False,
        )
    return (result.cdr3, result.junction) if result.is_standardized else (cdr3, result.attempted_fix)


def harmonize_sequences(bc, table: pd.DataFrame) -> pd.DataFrame:
    """
    Preprocesses CDR3 sequences, epitope sequences, and gene names in a harmonized way.
    The following steps are performed:
    1. Clean epitope sequences (remove flanking residues)
    2. Add IEDB IRI and corresponding antigen information (species and antigen name) where missing
    3. Harmonize species terms for antigen species and receptor chain species
    4. Normalize VDJ-gene names to IMGT standards
    5. Clean CDR3 sequences (normalizes junction_aas)
    6. Convert MHC gene names to IMGT (for human)

    """

    # Clean epitope sequences
    if REGISTRY_KEYS.EPITOPE_KEY in table.columns:
        table[REGISTRY_KEYS.EPITOPE_KEY] = table[REGISTRY_KEYS.EPITOPE_KEY].apply(_process_epitope_sequence)

    # Map epitope sequences to IEDB-IRI mapping + extract species names
    if REGISTRY_KEYS.EPITOPE_IEDB_ID_KEY not in table.columns:
        valid_epitopes = table[REGISTRY_KEYS.EPITOPE_KEY].dropna().unique().tolist()
        if len(valid_epitopes) > 0:
            # Sent API request to get IEDB IRIs and antigen information for epitopes
            epitope_map = get_iedb_ids_batch(bc, valid_epitopes)

        # Add column with IEDB IRIs corresponding to the epitope AA sequence
        iri_mapping = {epitope: data["iri"] for epitope, data in epitope_map.items()}
        table[REGISTRY_KEYS.EPITOPE_IEDB_ID_KEY] = table[REGISTRY_KEYS.EPITOPE_KEY].replace(iri_mapping)

        # Fill missing antigen and antigen species pairs if at least one is missing using information from IEDB
        organism_mapping = {epitope: data["organism"] for epitope, data in epitope_map.items() if data["organism"] is not None}
        antigen_mapping = {epitope: data["antigen"] for epitope, data in epitope_map.items() if data["antigen"] is not None}

        # Check if columns exist, create them if they don't
        if REGISTRY_KEYS.ANTIGEN_ORGANISM_KEY not in table.columns:
            table[REGISTRY_KEYS.ANTIGEN_ORGANISM_KEY] = None
        if REGISTRY_KEYS.ANTIGEN_KEY not in table.columns:
            table[REGISTRY_KEYS.ANTIGEN_KEY] = None

        # Create boolean masks for missing values
        antigen_missing = table[REGISTRY_KEYS.ANTIGEN_KEY].isna()
        organism_missing = table[REGISTRY_KEYS.ANTIGEN_ORGANISM_KEY].isna()
        at_least_one_missing = antigen_missing | organism_missing

        # Get epitopes where at least one value is missing
        epitopes_to_fill = table[REGISTRY_KEYS.EPITOPE_KEY][at_least_one_missing]

        # Fill both antigen and organism for rows where at least one is missing

        for idx in epitopes_to_fill.index:
            epitope = epitopes_to_fill.loc[idx]

            # If antigen or antigen species is missing, fill both antigen and antigen species with IEDB values
            if epitope in antigen_mapping:
                table.loc[idx, REGISTRY_KEYS.ANTIGEN_KEY] = antigen_mapping[epitope]
                table.loc[idx, REGISTRY_KEYS.ANTIGEN_ORGANISM_KEY] = organism_mapping[epitope]

    # Harmonize/clean species terms for both, antigen species and receptor chain species, using rules defined in map_species_terms
    if REGISTRY_KEYS.ANTIGEN_ORGANISM_KEY in table.columns:
        antigen_species_harmonized_map = map_species_terms(table[REGISTRY_KEYS.ANTIGEN_ORGANISM_KEY].dropna().unique().tolist())
        table[REGISTRY_KEYS.ANTIGEN_ORGANISM_KEY] = table[REGISTRY_KEYS.ANTIGEN_ORGANISM_KEY].replace(antigen_species_harmonized_map)

    if REGISTRY_KEYS.CHAIN_1_ORGANISM_KEY in table.columns:
        chain_1_species_map = map_species_terms(table[REGISTRY_KEYS.CHAIN_1_ORGANISM_KEY].dropna().unique().tolist())
        table[REGISTRY_KEYS.CHAIN_1_ORGANISM_KEY] = table[REGISTRY_KEYS.CHAIN_1_ORGANISM_KEY].replace(chain_1_species_map)

    if REGISTRY_KEYS.CHAIN_2_ORGANISM_KEY in table.columns:
        chain_2_species_map = map_species_terms(table[REGISTRY_KEYS.CHAIN_2_ORGANISM_KEY].dropna().unique().tolist())
        table[REGISTRY_KEYS.CHAIN_2_ORGANISM_KEY] = table[REGISTRY_KEYS.CHAIN_2_ORGANISM_KEY].replace(chain_2_species_map)

    # Clean/delete brackets from the antigen names
    antigen_names_clean = map_antigen_names(table[REGISTRY_KEYS.ANTIGEN_KEY].dropna().unique().tolist())
    table[REGISTRY_KEYS.ANTIGEN_KEY] = table[REGISTRY_KEYS.ANTIGEN_KEY].replace(antigen_names_clean)

    # Normalize V and J genes, standardize CDR3 sequences and compute junctions
    for i in [1, 2]:
        getLogger("biocypher").info(f"Harmonizing V/J gene names and CDR3 sequences for chain {i} with tidytcells.")
        receptor_type = getattr(REGISTRY_KEYS, f"CHAIN_{i}_TYPE_KEY")
        cdr3_col = getattr(REGISTRY_KEYS, f"CHAIN_{i}_CDR3_KEY")
        junction_col = getattr(REGISTRY_KEYS, f"CHAIN_{i}_JUNCTION_AA_KEY")
        v_gene_col = getattr(REGISTRY_KEYS, f"CHAIN_{i}_V_GENE_KEY")
        j_gene_col = getattr(REGISTRY_KEYS, f"CHAIN_{i}_J_GENE_KEY")
        species_col = getattr(REGISTRY_KEYS, f"CHAIN_{i}_ORGANISM_KEY")

        table[v_gene_col] = table.apply(
            lambda row: _process_gene(
                row[v_gene_col],
                row[species_col] if isinstance(row[species_col], str) else None,
                is_ig=_is_ig_locus(row[receptor_type]),
            ),
            axis=1,
        )
        table[j_gene_col] = table.apply(
            lambda row: _process_gene(
                row[j_gene_col],
                row[species_col] if isinstance(row[species_col], str) else None,
                is_ig=_is_ig_locus(row[receptor_type]),
            ),
            axis=1,
        )
        has_junction = junction_col in table.columns  # IEDB and CEDAR already have junctions.
        results = table.apply(
            lambda row: _process_cdr3_to_junction(
                row[junction_col] if has_junction else None,
                row[cdr3_col],
                row[species_col] if isinstance(row[species_col], str) else None,
                row[j_gene_col] if isinstance(row[j_gene_col], str) else None,
                locus=str(row[receptor_type]).strip().upper() if isinstance(row[receptor_type], str) else None,
                is_igh=str(row[receptor_type]).strip().upper() == "IGH",
            ),
            axis=1,
        )
        table[cdr3_col] = results.apply(lambda t: t[0])
        table[junction_col] = results.apply(lambda t: t[1])
    getLogger("biocypher").info("Processing MHC gene names for human records with tidytcells.")
    table[REGISTRY_KEYS.MHC_GENE_1_KEY] = table.apply(
        lambda row: (
            _process_mhc(
                row[REGISTRY_KEYS.MHC_GENE_1_KEY],
                "homosapiens",  # currently only supported species
                is_ig=False,
            )
            if (
                isinstance(row[REGISTRY_KEYS.CHAIN_1_ORGANISM_KEY], str)
                and row[REGISTRY_KEYS.CHAIN_1_ORGANISM_KEY].lower() == "homo sapiens"
            )
            or (
                isinstance(row[REGISTRY_KEYS.CHAIN_2_ORGANISM_KEY], str)
                and row[REGISTRY_KEYS.CHAIN_2_ORGANISM_KEY].lower() == "homo sapiens"
            )
            else row[REGISTRY_KEYS.MHC_GENE_1_KEY]
        ),
        axis=1,
    )

    table[REGISTRY_KEYS.MHC_CLASS_KEY] = table[REGISTRY_KEYS.MHC_GENE_1_KEY].apply(get_mhc_class)
    if REGISTRY_KEYS.MHC_GENE_2_KEY not in table.columns:
        table[REGISTRY_KEYS.MHC_GENE_2_KEY] = None
    class_i_missing_gene_2 = (table[REGISTRY_KEYS.MHC_CLASS_KEY] == "I") & table[REGISTRY_KEYS.MHC_GENE_2_KEY].isnull()
    table.loc[class_i_missing_gene_2, REGISTRY_KEYS.MHC_GENE_2_KEY] = "B2M"
    if REGISTRY_KEYS.TISSUE_KEY in table.columns:
        table[REGISTRY_KEYS.TISSUE_KEY] = table[REGISTRY_KEYS.TISSUE_KEY].apply(get_tissue_source)

    return table


_IEDB_API_RETRY_STATUSES = {429, 500, 502, 503, 504}
_IEDB_API_GATEWAY_STATUSES = {500, 502, 504}
_IEDB_API_MAX_ATTEMPTS = 6
_IEDB_API_BASE_DELAY = 5.0  # seconds; doubled per attempt -> 5, 10, 20, 40, 80 (~2.5 min in total)
_IEDB_API_MAX_DELAY = 120.0
_IEDB_EXACT_CHUNK_SIZE = 150
# Substring (`ilike *X*`) queries scan the whole epitope table: ~0.6 s per epitope, and the API gateway gives up
# after ~40 s (HTTP 502). 25 epitopes (~15 s) leaves headroom; heavier chunks are split on demand.
_IEDB_SUBSTRING_CHUNK_SIZE = 25


class IEDBAPIError(RuntimeError):
    """Raised when a query-api.iedb.org request still fails after all retries."""


class IEDBAPIQueryTooHeavyError(IEDBAPIError):
    """Raised (without retrying) when the API gateway gives up on a query; the caller should split it."""


def _iedb_api_get(bc: BioCypher, request_name: str, url: str, splittable: bool = False) -> list[dict]:
    """
    Fetches (and caches via BioCypher) one query-api.iedb.org request, retrying transient failures.

    The API rate-limits bursts of requests with HTTP 429 and occasionally answers 5xx or drops connections.
    These are retried with exponential backoff (honouring ``Retry-After``). Failed requests are not cached by
    BioCypher, so a retry really re-queries the API. If a request still fails, an :class:`IEDBAPIError` is raised:
    silently returning no data would drop IEDB IDs / PMIDs / assay methods from the release without notice.

    With ``splittable=True``, a gateway error (500/502/504) raises :class:`IEDBAPIQueryTooHeavyError` right away:
    these are deterministic timeouts of queries that are too heavy, so retrying the same query does not help.
    """
    logger = getLogger("biocypher")
    for attempt in range(1, _IEDB_API_MAX_ATTEMPTS + 1):
        try:
            paths = bc.download(APIRequest(name=request_name, url_s=[url], lifetime=30))
            with open(paths[0]) as f:
                return json.load(f)
        except requests.HTTPError as e:
            response = e.response
            status = response.status_code if response is not None else None
            if status not in _IEDB_API_RETRY_STATUSES:
                raise IEDBAPIError(f"IEDB API request {request_name} failed with HTTP {status}: {url[:200]}") from e
            if splittable and status in _IEDB_API_GATEWAY_STATUSES:
                raise IEDBAPIQueryTooHeavyError(f"IEDB API gateway error (HTTP {status}) for {request_name}") from e
            retry_after = response.headers.get("Retry-After") if response is not None else None
            error = f"HTTP {status}"
        except (requests.ConnectionError, requests.Timeout) as e:
            retry_after = None
            error = type(e).__name__

        if attempt == _IEDB_API_MAX_ATTEMPTS:
            raise IEDBAPIError(f"IEDB API request {request_name} still failing after {attempt} attempts ({error}): {url[:200]}")

        delay = _IEDB_API_BASE_DELAY * 2 ** (attempt - 1)
        if retry_after is not None and retry_after.isdigit():
            delay = max(delay, float(retry_after))
        delay = min(delay, _IEDB_API_MAX_DELAY)
        logger.warning(f"IEDB API request {request_name} failed ({error}), retry {attempt}/{_IEDB_API_MAX_ATTEMPTS - 1} in {delay:.0f}s.")
        time.sleep(delay)


def get_iedb_ids_batch(bc: BioCypher, epitopes: list[str], chunk_size: int = _IEDB_EXACT_CHUNK_SIZE) -> dict[str, int]:
    """Retrieve IEDB IDs for multiple epitopes using batched requests.

    First tries exact matches, then falls back to substring matches for unmatched epitopes. Only an exact match
    yields an `iedb:` IRI; a substring match contributes the antigen annotation but leaves the `seq:` IRI alone.

    Args:
        bc: Biocypher instance for the donwnload
        epitopes: List of epitope sequences to query
        chunk_size: Size of chunks to break epitopes into (to avoid URL length limits)

    Returns:
        Dictionary mapping epitope sequences to their IEDB IDs (0 if not found)
    """
    base_url = "https://query-api.iedb.org/epitope_search"
    epitope_to_iedb = {}
    unmatched_epitopes = []
    annotated_count = 0
    epitopes = [e for e in epitopes if e is not None]

    # Step 1: Try exact matches first
    getLogger("biocypher").info("Mapping AA epitope sequences to IEDB IDs: exact matches...")

    for i in range(0, len(epitopes), chunk_size):
        chunk = epitopes[i : i + chunk_size]
        epitope_matches = _query_epitopes(bc, chunk, base_url, match_type="exact")

        # Map results to the dictionary
        for epitope in chunk:
            epitope_to_iedb[epitope] = {
                "iri": f"seq:{epitope}",
                "antigen": None,
                "organism": None,
            }  # Default value if not found

        for match in epitope_matches:
            # Handle both possible API return formats for epitope sequences
            if match["structure_descriptions"]:
                epitope_seq = match["structure_descriptions"][0]
            elif "linear_sequence" in match:
                epitope_seq = match["linear_sequence"]
            else:
                continue

            if epitope_seq in epitope_to_iedb:  # Only update if it's one we requested
                antigens = match.get("curated_source_antigens")
                if antigens:
                    antigen = antigens[0].get("name")
                    organism = antigens[0].get("source_organism_name")
                else:
                    antigen = None
                    organism = None

                epitope_to_iedb[epitope_seq] = {
                    "iri": f"iedb:{match.get('structure_id')}",
                    "antigen": antigen,
                    "organism": organism,
                }

    # Step 2: Collect epitopes without matches and try string matching
    unmatched_epitopes = [ep for ep, info in epitope_to_iedb.items() if info["iri"] == f"seq:{ep}"]

    if unmatched_epitopes:
        getLogger("biocypher").info(
            f"Found {len(epitopes) - len(unmatched_epitopes)} exact IEDB ID matches. "
            f"Trying substring matches for {len(unmatched_epitopes)} remaining epitopes..."
        )
        chunk_size = _IEDB_SUBSTRING_CHUNK_SIZE

        for i in range(0, len(unmatched_epitopes), chunk_size):
            chunk = unmatched_epitopes[i : i + chunk_size]
            substring_matches = _query_epitopes(bc, chunk, base_url, match_type="substring")

            for epitope_seq in chunk:
                best_match = None
                min_length = float("inf")

                # Find matches where the epitope is a substring
                for match in substring_matches:
                    if epitope_seq in match["linear_sequence"] and len(match["linear_sequence"]) < min_length:
                        best_match = match
                        min_length = len(match["linear_sequence"])

                # Update the dictionary if a match was found
                if best_match:
                    antigens = best_match.get("curated_source_antigens")
                    if antigens:
                        antigen = best_match.get("curated_source_antigens")[0].get("name")
                        organism = best_match.get("curated_source_antigens")[0].get("source_organism_name")
                    else:
                        antigen = None
                        organism = None

                    epitope_to_iedb[epitope_seq] = {
                        "iri": f"seq:{epitope_seq}",
                        "antigen": antigen,
                        "organism": organism,
                    }
                    annotated_count += 1

    # Final statistics
    matched_count = sum(1 for ep, info in epitope_to_iedb.items() if info["iri"].startswith("iedb:"))
    total_eps = len(epitopes)
    getLogger("biocypher").info(
        f"Epitope mapping results: {matched_count} of {total_eps} epitopes matched to IEDB IDs "
        f"({matched_count / total_eps * 100:.1f}%); {annotated_count} more annotated from a substring match but "
        "kept under their own sequence ID."
    )
    return epitope_to_iedb


def _query_epitopes(bc: BioCypher, epitopes: list[str], base_url: str, match_type: str = "exact") -> list[dict]:
    """Like :func:`_get_epitope_data`, but halves the chunk (recursively) when the API gateway times out on it."""
    try:
        return _get_epitope_data(bc, epitopes, base_url, match_type, splittable=len(epitopes) > 1)
    except IEDBAPIQueryTooHeavyError:
        mid = len(epitopes) // 2
        getLogger("biocypher").warning(
            f"IEDB API timed out on a {match_type} query for {len(epitopes)} epitopes; splitting into {mid} + {len(epitopes) - mid}."
        )
        return _query_epitopes(bc, epitopes[:mid], base_url, match_type) + _query_epitopes(bc, epitopes[mid:], base_url, match_type)


def _get_epitope_data(bc: BioCypher, epitopes: list[str], base_url: str, match_type: str = "exact", splittable: bool = False) -> list[dict]:
    """Get epitope data.

    Args:
        bc: Biocypher instance for the donwnload
        epitopes: List of epitope sequences to query
        base_url: Base URL for the API endpoint
        match_type: Type of matching to perform ("exact" or "substring")

    Returns:
        List of epitope data dictionaries
    """
    if match_type == "exact":
        request_hash = hashlib.md5("_".join(sorted(epitopes)).encode()).hexdigest()
        request_name = f"iedb_exact_matches_{request_hash}"
        epitope_list = f"({','.join([f'{e}' for e in epitopes])})"
        check = f"linear_sequence=in.{epitope_list}"
        url = f"{base_url}?{check}&select=structure_id,structure_descriptions,linear_sequence,curated_source_antigens&order=structure_id"
        getLogger("biocypher").info(f"Request URL: {url[:100]}..." if len(url) > 100 else f"Request URL: {url}")

    else:
        request_hash = hashlib.md5("_".join(sorted(epitopes)).encode()).hexdigest()
        request_name = f"iedb_substring_matches{request_hash}"
        conditions = [f"linear_sequence.ilike.*{e}*" for e in epitopes]
        check = f"or=({','.join(conditions)})"
        url = f"{base_url}?{check}&select=structure_id,structure_descriptions,linear_sequence,curated_source_antigens&order=structure_id"

    return _iedb_api_get(bc, request_name, url, splittable=splittable)


def get_pmids_batch(bc: BioCypher, reference_urls: list[int], chunk_size: int = 150) -> dict[int, str]:
    """Retrieve PubMed IDs for multiple IEDB reference IDs using batched requests.

    Args:
        bc: BioCypher instance for the download
        reference_urls: List of IEDB reference URLs with IDs to query
        chunk_size: Size of chunks to break reference IDs into (to avoid URL length limits)

    Returns:
        Dictionary mapping IEDB reference IDs to their PubMed IDs (None if not found)
    """
    reference_ids_dic = {url: re.findall(r"\d+", url)[-1] for url in reference_urls if re.findall(r"\d+", url)}
    reference_ids = reference_ids_dic.values()

    base_url = "https://query-api.iedb.org/reference_export"
    reference_to_pmid = {}
    reference_ids = [ref_id for ref_id in reference_ids if ref_id is not None]

    getLogger("biocypher").info(f"Mapping {len(reference_ids)} IEDB reference IDs to PubMed IDs...")

    for i in range(0, len(reference_ids), chunk_size):
        chunk = reference_ids[i : i + chunk_size]
        reference_data = _get_reference_data(bc, chunk, base_url)

        # Initialize all reference IDs in chunk with None
        for ref_id in chunk:
            reference_to_pmid[ref_id] = f"no_pmid_{ref_id}"

        # Update with found matches
        for match in reference_data:
            ref_id = match.get("reference_id")
            pmid = match.get("reference__pmid")

            if str(ref_id) in reference_to_pmid and pmid is not None:
                # Only update if it's one we requested
                reference_to_pmid[str(ref_id)] = str(pmid)

    # Final statistics
    matched_count = sum(1 for ref_id, pmid in reference_to_pmid.items() if pmid is not None)
    total_refs = len(reference_ids)
    getLogger("biocypher").info(
        f"PMID mapping results: {matched_count} of {total_refs} reference IDs "
        f"matched to PubMed IDs ({matched_count / total_refs * 100:.1f}%)"
    )

    urls_to_pmids = {url: reference_to_pmid[id_val] for url, id_val in reference_ids_dic.items() if id_val in reference_to_pmid}

    return urls_to_pmids


def _get_reference_data(bc: BioCypher, reference_ids: list[int], base_url: str) -> list[dict]:
    """Get reference data for PubMed ID mapping.

    Args:
        bc: Biocypher instance for the download
        reference_ids: List of IEDB reference IDs to query
        base_url: Base URL for the API endpoint

    Returns:
        List of reference data dictionaries
    """
    request_hash = hashlib.md5("_".join(sorted(map(str, reference_ids))).encode()).hexdigest()
    request_name = f"iedb_reference_pmids_{request_hash}"

    reference_list = f"({','.join(map(str, reference_ids))})"
    check = f"reference_id=in.{reference_list}"
    url = f"{base_url}?{check}&select=reference_id,reference__pmid"

    getLogger("biocypher").info(f"Request URL: {url[:100]}..." if len(url) > 100 else f"Request URL: {url}")

    return _iedb_api_get(bc, request_name, url)


# IEDB/CEDAR receptor exports tag each record only with assay IDs; the method lives
# in the assay record on query-api.iedb.org. Rather than query the ~10k referenced
# IDs in batches (the API 502s on `in.()` lists longer than ~350), we page the whole
# "T-cell assays that have a TCR receptor" slice in one keyset-paginated sweep
# (~10.5k rows, 2 requests) and reuse it for both databases. Memoized per process so
# the second adapter (CEDAR) is free.
_ASSAY_METHODS_PAGE_SIZE = 10000
_tcr_assay_methods_memo: dict[str, str] | None = None


def fetch_tcr_assay_methods(bc: BioCypher) -> dict[str, str]:
    """Return ``{assay_id: assay_names}`` for every IEDB/CEDAR TCR-linked T-cell assay.

    ``assay_names`` has the shape ``"<readout>|<technique>[|<unit>]"`` and is fed to
    :func:`iggytop.adapters.mapping_utils.harmonize_assay_iedb`.
    """
    global _tcr_assay_methods_memo
    if _tcr_assay_methods_memo is not None:
        return _tcr_assay_methods_memo

    base_url = (
        "https://query-api.iedb.org/tcell_search"
        "?tcr_receptor_group_id=not.is.null"
        "&select=tcell_id,assay_names"
        f"&order=tcell_id&limit={_ASSAY_METHODS_PAGE_SIZE}"
    )
    assay_to_names: dict[str, str] = {}
    cursor: int | None = None

    getLogger("biocypher").info("Fetching IEDB/CEDAR TCR assay methods...")

    for _page in range(50):  # safety bound; ~2 pages in practice
        url = base_url if cursor is None else f"{base_url}&tcell_id=gt.{cursor}"
        rows = _get_assay_page(bc, url)
        if not rows:
            break
        for row in rows:
            assay_id = row.get("tcell_id")
            names = row.get("assay_names")
            if assay_id is not None and names:
                assay_to_names[str(assay_id)] = names
        if len(rows) < _ASSAY_METHODS_PAGE_SIZE:
            break
        cursor = rows[-1]["tcell_id"]

    getLogger("biocypher").info(f"Fetched {len(assay_to_names)} TCR-linked assay method records.")
    _tcr_assay_methods_memo = assay_to_names
    return assay_to_names


def map_assay_ids_to_methods(bc: BioCypher, assay_id_series: "pd.Series", source: str = "IEDB") -> tuple["pd.Series", "pd.Series"]:
    """Resolve IEDB/CEDAR per-record assay-id strings to harmonized assay columns.

    Args:
        bc: BioCypher instance for the (cached) API downloads.
        assay_id_series: Series of comma-joined assay-id strings, one per record
            (e.g. ``"1548960, 1583178"``).
        source: DB name used when logging unmapped assay techniques.

    Returns:
        ``(assay_method_raw, assay_category)`` Series aligned to ``assay_id_series``.
    """
    names_by_id = fetch_tcr_assay_methods(bc)

    def _row(value):
        if value is None or pd.isna(value):
            return (None, "unknown")
        names = [names_by_id.get(p.strip()) for p in str(value).split(",") if p.strip().isdigit()]
        return harmonize_assay_iedb([n for n in names if n], source=source)

    resolved = assay_id_series.apply(_row)
    return resolved.apply(lambda t: t[0]), resolved.apply(lambda t: t[1])


def _get_assay_page(bc: BioCypher, url: str) -> list[dict]:
    """Fetch one keyset-paginated page of ``tcell_id, assay_names`` rows (cached)."""
    request_hash = hashlib.md5(url.encode()).hexdigest()
    return _iedb_api_get(bc, f"iedb_tcr_assay_methods_{request_hash}", url)


def save_airr_cells_json(airrcells: List[AirrCell], directory: str, filename: str = None, metadata: dict = None) -> None:
    """
    Save a list of AirrCell objects to a compressed JSON file with auto-generated filename.

    Args:
        airrcells (List[AirrCell]): List of AirrCell objects to save.
        directory (str): Directory path where to save the JSON file (e.g., "../data").
        filename (str, optional): Filename without extension.
        metadata (dict, optional): Metadata to include in the JSON file.
    """
    serialized_data = []

    for cell in airrcells:
        cell_data = {
            **dict(cell),
            "chains": cell.chains,
        }
        serialized_data.append(cell_data)

    output_data = serialized_data
    if metadata:
        output_data = {"metadata": metadata, "cells": serialized_data}

    # Generate filename with current date
    current_date = datetime.now().strftime("%Y%m%d%H%M%S")  # Format: YYYYMMDDHHMMSS
    if filename:
        filename = f"{filename}.json.gz"
    else:
        filename = f"airr_cells_{current_date}.json.gz"

    # Create full filepath
    filepath = os.path.join(directory, filename)

    # Create directory if it doesn't exist
    os.makedirs(directory, exist_ok=True)

    # Save as compressed JSON
    with gzip.open(filepath, "wt", encoding="utf-8") as f:
        json.dump(output_data, f, indent=2, ensure_ascii=False)

    getLogger("biocypher").info(f"Compressed JSON saved to: {filepath}")


def get_github_file_last_modified(repo_name: str, file_path: str, branch: str = "main") -> str | None:
    """
    Fetches the date of the most recent commit that touched a file in a public GitHub repository.

    Used as a stand-in "version" for source databases that are hosted as a single file on GitHub
    and don't otherwise expose a version number.

    Args:
        repo_name: GitHub repository in "owner/repo" format.
        file_path: Path to the file within the repository.
        branch: Branch to check. Defaults to "main".

    Returns:
        The commit date as an ISO date string (YYYY-MM-DD), or None if it could not be determined.
    """
    api_url = f"https://api.github.com/repos/{repo_name}/commits"
    params = {"path": file_path, "sha": branch, "per_page": 1}
    headers = {"Accept": "application/vnd.github.v3+json", "User-Agent": "iggytop-metadata-fetcher"}
    github_token = os.getenv("GITHUB_TOKEN")
    if github_token:
        headers["Authorization"] = f"token {github_token}"

    try:
        response = requests.get(api_url, headers=headers, params=params, timeout=10)
        if response.status_code == 200:
            commits = response.json()
            if commits:
                commit_date = commits[0]["commit"]["committer"]["date"]
                return commit_date[:10]  # YYYY-MM-DD
    except Exception:
        pass
    return None


def get_previous_release_metadata(repo_name: str = "biocypher/iggytop") -> dict | None:
    """
    Fetches metadata from the latest GitHub release of iggytop.
    """
    api_url = f"https://api.github.com/repos/{repo_name}/releases/latest"
    headers = {"Accept": "application/vnd.github.v3+json", "User-Agent": "iggytop-metadata-fetcher"}
    github_token = os.getenv("GITHUB_TOKEN")
    if github_token:
        headers["Authorization"] = f"token {github_token}"

    try:
        response = requests.get(api_url, headers=headers, timeout=10)
        if response.status_code == 200:
            release_data = response.json()
            # Try to find a metadata asset or parse it from the release body/assets
            # For now, we'll look for a specific 'metadata.json' asset if it exists
            for asset in release_data.get("assets", []):
                if asset["name"] == "metadata.json":
                    meta_url = asset["browser_download_url"]
                    meta_res = requests.get(meta_url, timeout=10)
                    if meta_res.status_code == 200:
                        return meta_res.json()
    except Exception:
        pass
    return None


def save_airr_cells_csv(airr_cells: List, directory: str) -> None:
    """
    Convert list of AirrCell objects to CSV format and save as compressed file.

    Args:
        airr_cells: List of AirrCell objects
        directory: Directory path where to save the CSV file (e.g., "../data")
    """
    rows = []

    for cell in airr_cells:
        row = {}

        # Add cell-level attributes (no prefix needed)
        # AirrCell implements MutableMapping, so we can iterate through it
        for key, value in cell.items():
            row[key] = value

        # Process chains using the chains property
        tra_chain = None
        trb_chain = None
        other_chains = []

        for chain in cell.chains:
            locus = chain.get("locus", "").upper()

            if locus == "TRA":
                tra_chain = chain
            elif locus == "TRB":
                trb_chain = chain
            else:
                other_chains.append((locus, chain))

        # Add TRA chain with chain_1_ prefix
        if tra_chain:
            for key, value in tra_chain.items():
                prefixed_key = f"chain_1_{key}"
                row[prefixed_key] = value

        # Add TRB chain with chain_2_ prefix
        if trb_chain:
            for key, value in trb_chain.items():
                prefixed_key = f"chain_2_{key}"
                row[prefixed_key] = value

        # Add other chains with their locus as prefix
        for locus, chain in other_chains:
            for key, value in chain.items():
                prefixed_key = f"chain_{locus.lower()}_{key}"
                row[prefixed_key] = value

        rows.append(row)

    # Create DataFrame
    df = pd.DataFrame(rows)

    # Generate filename with current date
    current_date = datetime.now().strftime("%d%m%Y")  # Format: DDMMYYYY
    filename = f"airr_cells_tabular_{current_date}.csv.gz"

    # Create full filepath
    filepath = os.path.join(directory, filename)

    # Create directory if it doesn't exist
    os.makedirs(directory, exist_ok=True)

    # Save to compressed CSV
    df.to_csv(filepath, index=False, compression="gzip")

    getLogger("biocypher").info(f"Compressed CSV saved to: {filepath}")
    getLogger("biocypher").info(f"Shape: {df.shape}")


def aggregate_unique_joined(series, separator="|"):
    """
    Helper function to aggregate unique values into a joined string.

    Values already containing ``separator`` (e.g. a record supported by several
    assays) are split first, so aggregating across rows composes cleanly instead
    of nesting joined strings.
    Warns if string 'nan' are found.
    """
    values = set()
    for v in series:
        if pd.isna(v) or str(v).lower() == "nan":
            continue

        for part in str(v).split(separator):
            s_v = part.strip()
            if s_v and s_v.lower() != "nan":
                values.add(s_v)
    if len(values) == 0:
        return None
    return separator.join(sorted(values))


def deduplicate_and_aggregate(adata, subset_cols, agg_cols, separator="|"):
    """
    Deduplicates AnnData based on subset_cols and aggregates values in agg_cols.
    Uses scirpy airr_context to access TCR-specific columns if needed.
    """
    with ir.get.airr_context(adata, ["v_call", "j_call", "junction_aa"], chain=["VJ_1", "VDJ_1"]) as m:
        obs_df = m.obs.copy()

        # Verify columns exist
        for col in subset_cols + agg_cols:
            if col not in obs_df.columns:
                raise KeyError(f"Column '{col}' not found in AnnData observations.")

        # Identify first occurrences based on subset_cols
        # Use drop_duplicates to find indices of records to keep
        # This is more robust than ~duplicated() when dealing with AIRR context/different views
        keep_indices = obs_df.reset_index().drop_duplicates(subset=subset_cols).set_index("cell_id").index

        # Define aggregation map
        agg_map = {col: (lambda s, sep=separator: aggregate_unique_joined(s, sep)) for col in agg_cols}

        # Group and aggregate
        # observed=True is used to avoid 'Product space too large' errors
        aggs = obs_df.groupby(subset_cols, observed=True, dropna=False, sort=False).agg(agg_map).reset_index()

        # Map aggregated info back to the deduplicated AnnData
        first_entries_keys = obs_df.loc[keep_indices, subset_cols].reset_index()
        final_info = first_entries_keys.merge(aggs, on=subset_cols, how="left")

    # Slice original AnnData using the identified indices
    deduplicated_adata = adata[keep_indices, :].copy()

    # Update aggregated columns
    # Ensure index alignment
    final_info.set_index("cell_id", inplace=True)
    for col in agg_cols:
        deduplicated_adata.obs[col] = final_info.loc[deduplicated_adata.obs.index, col].astype("string")

    return deduplicated_adata
