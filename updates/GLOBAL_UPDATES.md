# TELE-Vir Global Updates (by Topic)

Consolidated from all reports under `updates/`.

- **Source:** `updates/development_report_2026-05-22.md`
- **Period:** 23 May 2025 – 21 May 2026
- **Commits:** 139
- **Contributor:** SantosJGND
- **Active branches:** `install-stdl`, `develop`, `bwa-filter`, `expand_organisms`, `merge_safe`, `metaphlen`, `main`

---

## Deployment and Docker

- Dockerfile and `entrypoint.sh` introduced.
- Standalone deployment scripts removed; Docker became the primary deployment method.
- Container commands added: `move`, `install`, `update`, `check`, `status`, `sources`.
- `install_config.py` added to the files copied by the entrypoint.

## Configuration and Sources

- `sources.yaml` became the single source of truth (version `1.0`).
- `sources_cli.py` CLI added for querying available sources.
- Installation classes aligned with the YAML structure.
- All database download control moved into `sources.yaml`.
- Prebuilt index paths configured under `prebuilt_indices`, dependent only on `sources.yaml`.
- Dynamic request sequences made configurable through `sources.yaml` (`path` + `description`) and registered in `fastas["nuc"]` as `requests_<basename>`.
- RefSeq install configuration structure merged.

## Installation Tracking

- `utility_local.db` introduced to track installed databases and software.
- Standardized DB registration table with versions, descriptions, and paths.
- SQLAlchemy engine added with proper connection management.
- Automatic table reset on startup.
- Description columns added to registration tables.

## Status Dashboard

- `televir_status.py` added with a Tkinter-based graphical interface.
- Two-panel layout: Databases and Software tables with name, category, available, and installed columns.
- Version display added.
- "Check Status" button added for live refresh.
- Software checks integrated into the dashboard.

## Accession and Taxonomy Metadata

- Local SQLite accession DB added for taxid metadata storage.
- Nucleotide and protein taxid parsing with SQL persistence.
- Automatic NCBI taxdump download added for taxonomy resolution.
- Metadata processing optimized for both protein and nucleotide data.
- Accession ID parsing reverted to the legacy method.

## Downloads, Integrity, and Update Flow

- `file_dl` standardized all file downloads.
- Integrity verification added for downloaded sequence databases.
- Update mode made uniform: remove old data, re-download, re-register.
- Nucleotide updates disabled by default; traditional update mode used.
- 16S rRNA databases (RefSeq and SILVA) installed through the unified pipeline.
- Kaiju download fixed.
- MetaPhlAn database install corrected.
- Virosaurus download versions and filenames fixed.
- CLARK reinstated, updated, and enabled.

## Compression and File Handling

- `xopen` replaced with `bgzip` for compression.
- Host-file compression fix applied.
- File handling improved for host and protein downloads.

## BLAST and Fast Virome Explorer

- BLAST database indexes created for all protein and nucleotide databases.
- FVE BLAST databases registered in the SQL registration table.
- FVE databases limited to unsplit reference files.

## Host Genomes

- Host installation restored as part of the standard pipeline.
- Host and protein download file handling improved.
- Host-file compression fixed.

## Kraken2 and KrakenUniq

- Kraken2 viral changed to build-from-construct instead of download.
- Database links updated.
- Bacteria database support added.
- Standard database installed when bacteria is requested.
- Custom database handling improved.
- Prebuilt Kraken2 indices supported; expects `taxo.k2d` in the database directory.
- KrakenUniq database install registered.

## Centrifuge

- Legacy `centrifuge-download` Perl script deprecated.
- Switched to git-based Centrifuge install from source.
- Custom database download and rename logic added.
- Centrifuge standard 2016 database added and set to enabled by default.
- Prebuilt Centrifuge indices supported; expects `.1.cf` and `.2.cf` index files.

## Environments

- Dedicated conda YAML file and environment configuration added for assembly.

## Maintenance

- Code linting performed.
- Voyager checks fixed.
- FVE database registration and reference-file handling tightened.
- Overall extensible configuration moved from code changes to YAML-driven database addition.

---

## High-Level Impact

| Area | Change |
|------|--------|
| Deployment | Standalone → Docker-based (`move`/`install`/`update`/`check`) |
| Configuration | Hardcoded → centralized `sources.yaml` |
| Tracking | None → SQLite registration (`utility_local.db`) |
| UI | CLI-only → Tkinter GUI status dashboard |
| Centrifuge | Perl script → git source + custom DB download |
| Metadata | None → local accession DB with taxid resolution |
| Extensibility | Code changes required → YAML-driven database addition |
