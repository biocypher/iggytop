import gzip
import json
import os

import pytest
import requests
from scirpy.io._datastructures import AirrCell

from iggytop.adapters import utils
from iggytop.adapters.utils import IEDBAPIError, deduplicate_and_aggregate, get_file_checksum, save_airr_cells_json


def test_get_file_checksum(tmp_path):
    test_file = tmp_path / "test.txt"
    test_file.write_text("hello world")

    checksum = get_file_checksum(str(test_file))
    # SHA256 for "hello world"
    expected = "b94d27b9934d3e08a52e52d7da7dabfac484efe37a5380ee9088f7ace2efcde9"
    assert checksum == expected


def test_save_airr_cells_json_with_metadata(tmp_path):
    # Mock data
    cell = AirrCell("id1")
    cells = [cell]
    metadata = {"test": "data"}

    save_airr_cells_json(cells, directory=str(tmp_path), filename="test_output", metadata=metadata)

    output_path = tmp_path / "test_output.json.gz"
    assert os.path.exists(output_path)

    with gzip.open(output_path, "rt") as f:
        data = json.load(f)
        assert data["metadata"] == metadata
        assert len(data["cells"]) == 1
        assert data["cells"][0]["cell_id"] == "id1"


def test_deduplication_on_real_data_subset():
    """Test deduplication logic using the real data subset created for testing."""
    import anndata as ad

    test_subset_path = "tests/data/test_subset.h5ad"
    if not os.path.exists(test_subset_path):
        pytest.skip("Test subset data not found.")

    adata = ad.read_h5ad(test_subset_path)

    # We'll duplicate the first 5 rows to ensure we have something to deduplicate
    original_n_obs = adata.n_obs
    dup_adata = adata[:5].copy()
    # Modify PMIDs in duplicates to test aggregation
    dup_adata.obs["PMID"] = "NEW_PMID"

    combined_adata = ad.concat([adata, dup_adata])
    combined_adata.obs_names_make_unique()  # Ensure unique obs names for the duplicate

    subset_cols = ["VJ_1_junction_aa", "VJ_1_v_call", "VDJ_1_v_call", "VDJ_1_junction_aa", "iedb_iri"]
    agg_cols = ["PMID", "source"]

    # Run deduplication
    dedup = deduplicate_and_aggregate(combined_adata, subset_cols, agg_cols)

    # The number of observations should be exactly what we started with
    assert dedup.n_obs == original_n_obs

    # Check if aggregation worked for one of the duplicates
    # We check if the NEW_PMID was joined with the original PMID
    for i in range(5):
        pmid_val = dedup.obs["PMID"].iloc[i]
        assert "NEW_PMID" in pmid_val


class _FakeBioCypher:
    """Stands in for BioCypher.download: raises the queued errors, then writes `payload` to a JSON file."""

    def __init__(self, tmp_path, errors, payload=None):
        self.tmp_path = tmp_path
        self.errors = list(errors)
        self.payload = payload if payload is not None else [{"structure_id": 1}]
        self.calls = 0

    def download(self, resource):
        self.calls += 1
        if self.errors:
            raise self.errors.pop(0)
        path = self.tmp_path / f"{resource.name}.json"
        path.write_text(json.dumps(self.payload))
        return [str(path)]


def _http_error(status, retry_after=None):
    response = requests.Response()
    response.status_code = status
    if retry_after is not None:
        response.headers["Retry-After"] = retry_after
    return requests.HTTPError(f"{status} error", response=response)


@pytest.fixture
def sleeps(monkeypatch):
    calls = []
    monkeypatch.setattr(utils.time, "sleep", calls.append)
    return calls


def test_iedb_api_get_retries_rate_limit_then_succeeds(tmp_path, sleeps):
    bc = _FakeBioCypher(tmp_path, [_http_error(429), _http_error(503), requests.ConnectionError("reset")])
    assert utils._iedb_api_get(bc, "req", "https://query-api.iedb.org/x") == [{"structure_id": 1}]
    assert bc.calls == 4
    assert sleeps == [5.0, 10.0, 20.0]


def test_iedb_api_get_honours_retry_after(tmp_path, sleeps):
    bc = _FakeBioCypher(tmp_path, [_http_error(429, retry_after="30")])
    utils._iedb_api_get(bc, "req", "https://query-api.iedb.org/x")
    assert sleeps == [30.0]


def test_iedb_api_get_raises_after_max_attempts(tmp_path, sleeps):
    bc = _FakeBioCypher(tmp_path, [_http_error(429)] * utils._IEDB_API_MAX_ATTEMPTS)
    with pytest.raises(IEDBAPIError, match="still failing"):
        utils._iedb_api_get(bc, "req", "https://query-api.iedb.org/x")
    assert bc.calls == utils._IEDB_API_MAX_ATTEMPTS


def test_iedb_api_get_does_not_retry_client_errors(tmp_path, sleeps):
    bc = _FakeBioCypher(tmp_path, [_http_error(400)])
    with pytest.raises(IEDBAPIError, match="HTTP 400"):
        utils._iedb_api_get(bc, "req", "https://query-api.iedb.org/x")
    assert bc.calls == 1
    assert sleeps == []


def test_get_iedb_ids_batch_survives_rate_limit(tmp_path, sleeps):
    """A 429 on the exact-match batch must not leave the epitope unmapped (regression: TRAIT lost ~50% of IDs)."""
    payload = [
        {"structure_id": 42, "structure_descriptions": ["GILGFVFTL"], "linear_sequence": "GILGFVFTL", "curated_source_antigens": None}
    ]
    bc = _FakeBioCypher(tmp_path, [_http_error(429)], payload=payload)
    result = utils.get_iedb_ids_batch(bc, ["GILGFVFTL"])
    assert result["GILGFVFTL"]["iri"] == "iedb:42"


class _GatewayTimeoutAboveBioCypher(_FakeBioCypher):
    """Answers 502 for epitope queries with more than `max_epitopes` sequences, like the IEDB gateway timeout."""

    def __init__(self, tmp_path, max_epitopes):
        super().__init__(tmp_path, [], payload=[])
        self.max_epitopes = max_epitopes
        self.sizes = []

    def download(self, resource):
        n = resource.url_s[0].count("ilike")
        self.sizes.append(n)
        if n > self.max_epitopes:
            raise _http_error(502)
        return super().download(resource)


def test_substring_query_is_split_on_gateway_timeout(tmp_path, sleeps):
    bc = _GatewayTimeoutAboveBioCypher(tmp_path, max_epitopes=6)
    epitopes = [f"PEPTIDE{i:02d}" for i in range(25)]
    assert utils._query_epitopes(bc, epitopes, "https://query-api.iedb.org/epitope_search", match_type="substring") == []
    queried = sorted(s for s in bc.sizes if s <= 6)
    assert sum(queried) == 25  # every epitope ends up in exactly one successful query
    assert sleeps == []  # splitting, not waiting


def test_single_epitope_gateway_timeout_retries_then_raises(tmp_path, sleeps):
    bc = _GatewayTimeoutAboveBioCypher(tmp_path, max_epitopes=0)
    with pytest.raises(IEDBAPIError, match="still failing"):
        utils._query_epitopes(bc, ["PEPTIDE"], "https://query-api.iedb.org/epitope_search", match_type="substring")
    assert len(bc.sizes) == utils._IEDB_API_MAX_ATTEMPTS
