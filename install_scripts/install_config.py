from install_scripts.load_sources import (
    get_check_index_files,
    get_host_mapper_install,
    get_hosts_to_install,
    get_prebuilt_indices_tool,
    get_software_install,
)


class TelevirLayout:
    """Compatibility facade exposing installation settings from sources.yaml."""

    DATABASE_NAMES = {
        # Reference databases
        # RefSeq viral
        "install_refseq_viral_prot": ("refseq", "viral_protein"),
        "install_refseq_viral_gen": ("refseq", "viral_genome"),
        # RefSeq bacterial
        "install_refseq_bacterial_prot": ("refseq", "bacterial_protein"),
        "install_refseq_bacterial_gen": ("refseq", "bacterial_genome"),
        # Other protein databases
        "install_swissprot": ("protein", "swissprot"),
        "install_rvdb": ("protein", "rvdb"),
        "install_virosaurus": ("nucleotide", "virosaurus"),
        "install_refseq_16s": ("ribosomal_rna", "refseq_16s"),
        "install_ribo16s": ("ribosomal_rna", "silva_16s"),
        "install_ncbi_16s": ("ribosomal_rna", "ncbi_16s"),
    }

    SOFTWARE_NAMES = {
        "install_metaphlan": ("metaphlan", "default"),
        "install_krakenuniq": ("krakenuniq", "default"),
        "install_diamond": ("diamond", "swissprot"),
        "install_voyager_viral": ("voyager", "viral"),
        "install_clark": ("clark", "viral"),
        "install_blast": ("blast", "genome"),
        "install_fastviromeexplorer": ("fastviromeexplorer", "viral"),
        "install_esviritu": ("esviritu", "default"),
    }

    @property
    def HOSTS_TO_INSTALL(self) -> list:
        """
        intent: Expose selected host names for installation compatibility.
        constraints: value is read from installation.hosts_to_install in sources.yaml.
        side-effects: reads cached sources.yaml via load_sources.
        """
        return get_hosts_to_install()

    @property
    def install_bowtie2_depletion(self) -> bool:
        """
        intent: Expose the Bowtie2 host depletion install switch.
        constraints: value is read from installation.host_mappers.bowtie2.
        side-effects: reads cached sources.yaml via load_sources.
        """
        return get_host_mapper_install("bowtie2")

    @property
    def install_bwa_host(self) -> bool:
        """
        intent: Expose the BWA host install switch.
        constraints: value is read from installation.host_mappers.bwa.
        side-effects: reads cached sources.yaml via load_sources.
        """
        return get_host_mapper_install("bwa")

    @property
    def install_metaphlan(self) -> bool:
        """
        intent: Expose the MetaPhlAn software install switch.
        constraints: value is read from installation.software.metaphlan.
        side-effects: reads cached sources.yaml via load_sources.
        """
        return get_software_install("metaphlan")

    @property
    def install_voyager_viral(self) -> bool:
        """
        intent: Expose the Voyager viral software install switch.
        constraints: value is read from installation.software.voyager_viral.
        side-effects: reads cached sources.yaml via load_sources.
        """
        return get_software_install("voyager_viral")

    @property
    def install_krakenuniq(self) -> bool:
        """
        intent: Expose the KrakenUniq software install switch.
        constraints: value is read from installation.software.krakenuniq.
        side-effects: reads cached sources.yaml via load_sources.
        """
        return get_software_install("krakenuniq")

    @property
    def install_diamond(self) -> bool:
        """
        intent: Expose the DIAMOND software install switch.
        constraints: value is read from installation.software.diamond.
        side-effects: reads cached sources.yaml via load_sources.
        """
        return get_software_install("diamond")

    @property
    def install_fastviromeexplorer(self) -> bool:
        """
        intent: Expose the FastViromeExplorer software install switch.
        constraints: value is read from installation.software.fastviromeexplorer.
        side-effects: reads cached sources.yaml via load_sources.
        """
        return get_software_install("fastviromeexplorer")

    @property
    def install_clark(self) -> bool:
        """
        intent: Expose the CLARK software install switch.
        constraints: value is read from installation.software.clark.
        side-effects: reads cached sources.yaml via load_sources.
        """
        return get_software_install("clark")

    @property
    def install_blast(self) -> bool:
        """
        intent: Expose the BLAST software install switch.
        constraints: value is read from installation.software.blast.
        side-effects: reads cached sources.yaml via load_sources.
        """
        return get_software_install("blast")

    @property
    def install_esviritu(self) -> bool:
        """
        intent: Expose the EsViritu software install switch.
        constraints: value is read from installation.software.esviritu.
        side-effects: reads cached sources.yaml via load_sources.
        """
        return get_software_install("esviritu")

    @property
    def check_index_files(self) -> bool:
        """
        intent: Expose whether nucleotide index files should be checked.
        constraints: value is read from installation.check_index_files.
        side-effects: reads cached sources.yaml via load_sources.
        """
        return get_check_index_files()

    @property
    def PREBUILT_CENTRIFUGE_INDICES(self) -> list:
        """
        intent: Expose configured prebuilt Centrifuge index names for legacy callers.
        constraints: names are derived from databases.prebuilt_indices.centrifuge; empty if absent.
        side-effects: reads cached sources.yaml via load_sources.
        """
        indices = get_prebuilt_indices_tool("centrifuge")
        if isinstance(indices, dict):
            return list(indices.keys())
        return list(indices or [])

    @property
    def PREBUILT_KRAKEN2_INDICES(self) -> list:
        """
        intent: Expose configured prebuilt Kraken2 index names for legacy callers.
        constraints: names are derived from databases.prebuilt_indices.kraken2; empty if absent.
        side-effects: reads cached sources.yaml via load_sources.
        """
        indices = get_prebuilt_indices_tool("kraken2")
        if isinstance(indices, dict):
            return list(indices.keys())
        return list(indices or [])

    @property
    def install_hosts(self) -> bool:
        """
        intent: Determine whether any host mapper installation is enabled.
        constraints: true when either BWA or Bowtie2 host installation is enabled.
        side-effects: reads cached sources.yaml via load_sources.
        """
        if self.install_bwa_host or self.install_bowtie2_depletion:
            return True

        return False
