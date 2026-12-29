import gzip
import lzma
import os
import shutil
import sys
import types

import pytest

try:
    import decouple
except ImportError:
    decouple = types.ModuleType("decouple")

    def _config(key, default=None):
        if key in os.environ:
            return os.environ[key]
        if default is not None:
            return default
        raise KeyError(key)

    decouple.config = _config
    sys.modules["decouple"] = decouple

from install_scripts.modules import db_install
from install_scripts.modules.db_install import setup_dl


def write_fasta(path, headers, compression="gz"):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    opener = lzma.open if compression == "xz" else gzip.open
    with opener(path, "wt") as handle:
        for header in headers:
            handle.write(f">{header}\nMKT\n")


def add_protein_db(prep, db_key, headers, compression="gz", version="v1"):
    extension = "xz" if compression == "xz" else "gz"
    fasta_path = os.path.join(prep.seqdir, f"{db_key}.fa.{extension}")
    write_fasta(fasta_path, headers, compression=compression)
    prep.fastas["prot"][db_key] = [fasta_path]
    prep.db_versions[db_key] = {
        "version": version,
        "source_url": "https://example.org",
    }
    return fasta_path


@pytest.fixture
def prep(tmp_path):
    home = tmp_path / "televir"
    metadata = home / "metadata"
    metadata.mkdir(parents=True)
    params = {
        "HOME": str(home) + "/",
        "ENVSDIR": {"SOURCE": "", "ROOT": str(home / "environments")},
        "REQUEST_REFERENCES": {"FILES": []},
    }
    return setup_dl(params)


@pytest.mark.parametrize("db_key", ["viral_protein", "refseq_prot"])
def test_prot_metadata_uses_refseq_taxdump_for_current_and_legacy_keys(prep, db_key):
    taxonomy_dir = os.path.join(prep.metadir, "taxonomy")
    os.makedirs(taxonomy_dir, exist_ok=True)
    with open(os.path.join(taxonomy_dir, "names.dmp"), "w") as handle:
        handle.write("1\t|\tVirus A\t|\t\t|\tscientific name\t|\n")
        handle.write("2\t|\tVirus B\t|\t\t|\tscientific name\t|\n")

    fasta = add_protein_db(
        prep,
        db_key,
        [
            "YP_001.1 hypothetical protein [Virus A]",
            "YP_002.1 another protein [Virus B]",
        ],
    )

    prep.prot_metadata()

    rows = {row[1]: row for row in prep.accessions.search("YP_00", db_key)}
    assert rows["YP_001.1"][2] == "Virus A"
    assert rows["YP_001.1"][3] == 1
    assert rows["YP_002.1"][2] == "Virus B"
    assert rows["YP_002.1"][3] == 2

    outfile = os.path.join(prep.metadir, "protein_acc2taxid.tsv")
    assert os.path.isfile(outfile)
    with open(outfile) as handle:
        lines = handle.read().splitlines()
    assert lines[0] == "acc\ttaxid"
    assert "YP_001.1\t1" in lines
    assert not prep.accessions.needs_rebuild("protein", db_key, [fasta], "v1")


def test_prot_metadata_parses_rvdb_xz(prep, monkeypatch):
    fasta = add_protein_db(
        prep,
        "rvdb",
        ["RVDB|123|RVDB_ACC.1|description"],
        compression="xz",
    )
    calls = []

    def fake_populate(dbs_list):
        calls.append(list(dbs_list))
        return set()

    monkeypatch.setattr(prep, "populate_protein_taxids", fake_populate)
    prep.prot_metadata()

    assert calls == [["rvdb"]]
    rows = prep.accessions.search("RVDB_ACC", "rvdb")
    assert len(rows) == 1
    assert rows[0][1] == "RVDB_ACC.1"
    assert not prep.accessions.needs_rebuild("protein", "rvdb", [fasta], "v1")


@pytest.mark.parametrize(
    ("compression", "decompressor"),
    [("gz", "pigz"), ("xz", "xz")],
)
def test_iter_protein_records_native_pipeline(prep, compression, decompressor):
    if shutil.which("grep") is None or shutil.which(decompressor) is None:
        pytest.skip(f"{decompressor} or grep not available")
    fasta = add_protein_db(
        prep,
        "viral_protein",
        ["YP_001.1 protein [Virus A]"],
        compression=compression,
    )
    assert list(prep._iter_protein_records(fasta, "viral_protein")) == [
        ("viral_protein", "YP_001.1", "Virus A", "YP_001.1", None, fasta)
    ]


def test_iter_protein_records_falls_back_without_native_tools(prep, monkeypatch):
    monkeypatch.setattr(db_install.shutil, "which", lambda name: None)
    fasta = add_protein_db(
        prep,
        "viral_protein",
        ["YP_001.1 protein [Virus A]"],
        compression="gz",
    )
    assert list(prep._iter_protein_records(fasta, "viral_protein")) == [
        ("viral_protein", "YP_001.1", "Virus A", "YP_001.1", None, fasta)
    ]


def test_parse_protein_taxids_thread_matches_versioned_accessions(prep):
    fasta = add_protein_db(prep, "uniref90", ["ACC.1 protein"])
    prep.accessions.begin_db(
        "protein",
        "uniref90",
        [fasta],
        version="v1",
        source_url="https://example.org",
    )
    prep.accessions.insert_batch(
        "protein",
        [("uniref90", "ACC.1", "", "ACC.1", None, fasta)],
    )
    acc_dir = os.path.join(prep.metadir, "prot.accession2taxid")
    os.makedirs(acc_dir, exist_ok=True)
    doc = os.path.join(acc_dir, "prot.accession2taxid.FULL.1.gz")
    with gzip.open(doc, "wt") as handle:
        handle.write("accession\taccession.version\ttaxid\tgi\n")
        handle.write("ACC\tACC.1\t123\t0\n")
        handle.write("OTHER\tOTHER.1\t456\t0\n")

    errors = []
    prep._parse_protein_taxids_thread(
        1, acc_dir, ["uniref90"], errors=errors
    )
    assert errors == []
    prep.accessions.complete_db("protein", "uniref90")

    rows = prep.accessions.search("ACC.1", "uniref90")
    assert len(rows) == 1
    assert rows[0][3] == 123


def test_parse_protein_taxids_thread_matches_unversioned_and_multiple_rows(prep):
    fasta = add_protein_db(prep, "uniref90", ["UNV protein"])
    prep.accessions.begin_db(
        "protein",
        "uniref90",
        [fasta],
        version="v1",
        source_url="https://example.org",
    )
    prep.accessions.insert_batch(
        "protein",
        [
            ("uniref90", "UNV", "", "UNV", None, fasta),
            ("uniref90", "ACC.1", "", "ACC.1", None, fasta),
        ],
    )
    acc_dir = os.path.join(prep.metadir, "prot.accession2taxid")
    os.makedirs(acc_dir, exist_ok=True)
    doc = os.path.join(acc_dir, "prot.accession2taxid.FULL.1.gz")
    with gzip.open(doc, "wt") as handle:
        handle.write("accession\taccession.version\ttaxid\tgi\n")
        handle.write("UNV\tUNV.9\t111\t0\n")
        handle.write("ACC\tACC.1\t222\t0\n")
        handle.write("ACC\tACC.2\tnotanint\t0\n")

    errors = []
    prep._parse_protein_taxids_thread(
        1, acc_dir, ["uniref90"], errors=errors
    )
    assert errors == []
    prep.accessions.complete_db("protein", "uniref90")

    rows = {row[1]: row[3] for row in prep.accessions.search(None, "uniref90")}
    assert rows["UNV"] == 111
    assert rows["ACC.1"] == 222


def test_parse_protein_taxids_thread_reports_missing_shard(prep):
    errors = []
    prep._parse_protein_taxids_thread(
        2,
        os.path.join(prep.metadir, "prot.accession2taxid"),
        ["uniref90"],
        errors=errors,
    )
    assert errors
    assert "FULL.2" in errors[0][0]


def test_parse_protein_taxids_thread_reads_two_column_full_shard(prep):
    fasta = add_protein_db(prep, "swissprot", ["P12345 protein"])
    prep.accessions.begin_db(
        "protein",
        "swissprot",
        [fasta],
        version="v1",
        source_url="https://example.org",
    )
    prep.accessions.insert_batch(
        "protein",
        [
            ("swissprot", "P12345", "", "sp|P12345|NAME", None, fasta),
            ("swissprot", "P12346", "", "sp|P12346|NAME", None, fasta),
        ],
    )
    acc_dir = os.path.join(prep.metadir, "prot.accession2taxid")
    os.makedirs(acc_dir, exist_ok=True)
    doc = os.path.join(acc_dir, "prot.accession2taxid.FULL.1.gz")
    with gzip.open(doc, "wt") as handle:
        handle.write("accession.version\ttaxid\n")
        handle.write("P12345.1\t123\n")
        handle.write("OTHER.2\tnotanint\n")

    errors = []
    prep._parse_protein_taxids_thread(
        1, acc_dir, ["swissprot"], errors=errors
    )
    assert errors == []
    prep.accessions.complete_db("protein", "swissprot")

    rows = {row[1]: row[3] for row in prep.accessions.search(None, "swissprot")}
    assert rows["P12345"] == 123
    assert rows["P12346"] is None


def test_prot_metadata_multiple_batches_and_commits(prep, monkeypatch):
    headers = [
        f"YP_{index:06d}.1 protein [Virus {index}]" for index in range(12)
    ]
    fasta = add_protein_db(prep, "viral_protein", headers)
    prep.batch_size = 1
    monkeypatch.setattr(prep, "populate_protein_taxids", lambda dbs_list: set())

    prep.prot_metadata()

    rows = prep.accessions.search("YP_", "viral_protein")
    assert len(rows) == 12
    assert not prep.accessions.needs_rebuild(
        "protein", "viral_protein", [fasta], "v1"
    )


def test_generate_taxid2desc_streams_first_unique_taxid(prep):
    taxonomy_dir = os.path.join(prep.metadir, "taxonomy")
    os.makedirs(taxonomy_dir, exist_ok=True)
    names_dmp = os.path.join(taxonomy_dir, "names.dmp")
    with open(names_dmp, "w") as handle:
        handle.write("1\t|\tFirst Virus\t|\t\t|\tscientific name\t|\n")
        handle.write("1\t|\tDuplicate Virus\t|\t\t|\tscientific name\t|\n")
        handle.write("2\t|\tSynonym\t|\t\t|\tsynonym\t|\n")
        handle.write("2\t|\tSecond Virus\t|\t\t|\tscientific name\t|\n")
        handle.write("malformed line\n")

    assert prep._generate_taxid2desc_from_taxdump(None) is True
    outfile = os.path.join(prep.metadir, "taxid2desc.tsv")
    assert not os.path.exists(outfile + ".tmp")
    with open(outfile) as handle:
        lines = handle.read().splitlines()
    assert lines == [
        "taxid\tdescription",
        "1\tFirst Virus",
        "2\tSecond Virus",
    ]


def test_generate_taxid2desc_missing_taxdump_returns_false(prep):
    assert prep._generate_taxid2desc_from_taxdump(None) is False
    assert not os.path.exists(os.path.join(prep.metadir, "taxid2desc.tsv"))
    assert not os.path.exists(os.path.join(prep.metadir, "taxid2desc.tsv.tmp"))


def test_prot_metadata_failure_leaves_parsed(prep, monkeypatch):
    fasta = add_protein_db(prep, "swissprot", ["P12345 protein"])
    monkeypatch.setattr(prep, "populate_protein_taxids", lambda dbs_list: set(dbs_list))

    prep.prot_metadata()

    metadata = {row["db_key"]: row for row in prep.accessions.metadata()}
    assert metadata["swissprot"]["state"] == "parsed"
    assert prep.accessions.needs_rebuild("protein", "swissprot", [fasta], "v1")
    assert not prep.accessions.needs_parse("protein", "swissprot", [fasta], "v1")


def test_prot_metadata_uniref_header_taxid_skips_accession_scan(prep, monkeypatch):
    fasta = add_protein_db(
        prep,
        "uniref90",
        ["UniRef90_ACC1 Cluster: example n=1 TaxID=123 RepID=ACC1"],
    )

    def fail_get_prot():
        raise AssertionError("get_prot should not be called for header taxids")

    monkeypatch.setattr(prep, "get_prot", fail_get_prot)
    prep.prot_metadata()

    rows = prep.accessions.search("UniRef90_ACC1", "uniref90")
    assert len(rows) == 1
    assert rows[0][3] == 123
    assert not prep.accessions.needs_parse(
        "protein", "uniref90", [fasta], "v1"
    )


def test_prot_metadata_resumes_from_parsed_without_reparse(prep, monkeypatch):
    fasta = add_protein_db(prep, "swissprot", ["P12345 protein"])
    monkeypatch.setattr(prep, "populate_protein_taxids", lambda dbs_list: set(dbs_list))
    prep.prot_metadata()
    assert prep.accessions.metadata_state("protein", "swissprot") == "parsed"

    def fail_iter(*args, **kwargs):
        raise AssertionError("parsed database should not be reparsed")

    monkeypatch.setattr(prep, "_iter_protein_records", fail_iter)
    monkeypatch.setattr(prep, "populate_protein_taxids", lambda dbs_list: set())
    prep.prot_metadata()

    assert prep.accessions.metadata_state("protein", "swissprot") == "complete"
    assert not prep.accessions.needs_rebuild("protein", "swissprot", [fasta], "v1")


def test_iter_protein_records_swissprot_normalizes_accession(prep):
    fasta = add_protein_db(
        prep,
        "swissprot",
        ["sp|P12345|NAME protein description"],
    )
    assert list(prep._iter_protein_records(fasta, "swissprot")) == [
        (
            "swissprot",
            "P12345",
            "",
            "sp|P12345|NAME",
            None,
            fasta,
        )
    ]


def test_protein_source_manifest_roundtrip(prep):
    fasta = add_protein_db(prep, "swissprot", ["P12345 protein"])
    manifest_path = prep.write_protein_source_manifest()
    assert os.path.isfile(manifest_path)

    params = {
        "HOME": prep.home,
        "ENVSDIR": {"SOURCE": "", "ROOT": os.path.join(prep.home, "environments")},
        "REQUEST_REFERENCES": {"FILES": []},
    }
    restored = setup_dl(params)
    assert restored.load_protein_source_manifest() is True
    assert restored.fastas["prot"]["swissprot"] == [fasta]
    assert restored.db_versions["swissprot"]["version"] == "v1"


def test_resolve_optional_taxid_map_only_returns_existing_file(tmp_path):
    from install_scripts.main_install import resolve_optional_taxid_map

    missing = str(tmp_path / "missing.map")
    assert resolve_optional_taxid_map(missing) == ""
    existing = tmp_path / "present.map"
    existing.write_text("")
    assert resolve_optional_taxid_map(str(existing)) == str(existing)
