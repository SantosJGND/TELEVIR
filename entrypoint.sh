#!/bin/bash

set -e

# Load environment variables from image
if [ -f "/opt/data/televir.env" ]; then
    source /opt/data/televir.env
fi

# Allow override from environment
INSTALL_HOME=${INSTALL_HOME:-/opt/televir}
ENVDIR=${ENVDIR:-/opt/televir/environments}
SOURCE=${SOURCE:-/opt/conda/etc/profile.d/conda.sh}
TAXDUMP=${TAXDUMP:-/opt/taxdump.tar.gz}
UPDATE=${UPDATE:-false}

# Function to ensure directories exist
ensure_directories() {
    mkdir -p "$INSTALL_HOME"
    mkdir -p "$ENVDIR"
    mkdir -p "$INSTALL_HOME/ref_db"
    mkdir -p "$INSTALL_HOME/ref_fasta"
    mkdir -p "$INSTALL_HOME/metadata"
}

# Function to setup config in target directory
setup_config() {
    # Copy root config.py (with paths) to data directory
    if [ -f "/opt/televir-repo/config.py" ]; then
        cp /opt/televir-repo/config.py "$INSTALL_HOME/config.py"
    fi
    
    # Copy TelevirLayout config to data directory
    if [ -f "/opt/televir-repo/install_scripts/config.py" ]; then
        cp /opt/televir-repo/install_scripts/config.py "$INSTALL_HOME/install_scripts_config.py"
    fi
    
    # Copy televir.env for reference
    if [ -f "/opt/televir-repo/televir.env" ]; then
        cp /opt/televir-repo/televir.env "$INSTALL_HOME/televir.env"
    fi
    
    # Copy sources CLI tools for post-install use
    if [ -f "/opt/televir-repo/install_scripts/sources_cli.py" ]; then
        mkdir -p "$INSTALL_HOME/tools"
        cp /opt/televir-repo/install_scripts/sources_cli.py "$INSTALL_HOME/tools/"
        cp /opt/televir-repo/install_scripts/load_sources.py "$INSTALL_HOME/tools/"
    fi
    
    # Copy accession database CLI tools for post-install use
    if [ -f "/opt/televir-repo/install_scripts/accession_db_cli.py" ]; then
        mkdir -p "$INSTALL_HOME/tools"
        cp /opt/televir-repo/install_scripts/accession_db_cli.py "$INSTALL_HOME/tools/"
        cp /opt/televir-repo/install_scripts/modules/accession_store.py "$INSTALL_HOME/tools/"
    fi
    
    # Copy install_config.py for user modification
    if [ -f "/opt/televir-repo/install_scripts/install_config.py" ]; then
        mkdir -p "$INSTALL_HOME/tools"
        cp /opt/televir-repo/install_scripts/install_config.py "$INSTALL_HOME/tools/"
    fi
}

# Function to set permissions
set_permissions() {
    chmod -R 0777 "$INSTALL_HOME"
}

# Function to run installation
run_install() {
    local move_flag="$1"
    
    echo "---> Starting TELE-Vir installation..."
    echo "     INSTALL_HOME: $INSTALL_HOME"
    echo "     ENVDIR: $ENVDIR"
    echo "     UPDATE: $UPDATE"
    
    # Ensure directories exist
    ensure_directories
    
    setup_config
    
    # Run installation from repo, but install data to /opt/televir
    cd /opt/televir-repo
    /opt/venv/bin/python main.py \
    --docker \
    --envs \
    --setup_conda \
    --seqdl \
    --soft \
    --partial
    
    set_permissions
    
    echo "---> Installation complete!"
    echo "---> Installed to: $INSTALL_HOME"
}

# Function to update installation
run_update() {
    echo "---> Updating TELE-Vir installation..."
    echo "     INSTALL_HOME: $INSTALL_HOME"
    echo "     ENVDIR: $ENVDIR"
    
    UPDATE=true
    cd /opt/televir-repo
    
    /opt/venv/bin/python main.py \
    --docker \
    --envs \
    --setup_conda \
    --seqdl \
    --soft \
    --partial \
    --update
    
    echo "---> Update complete!"
}

# Function to check installation status
run_check() {
    echo "---> Checking TELE-Vir installation..."
    
    echo ""
    echo "=== TELE-Vir Repository ==="
    echo ""
    if [ -d "/opt/televir-repo" ]; then
        echo "Repository: /opt/televir-repo"
        echo "Contents:"
        ls -la /opt/televir-repo/
    else
        echo "No repository found at /opt/televir-repo"
    fi
    
    echo ""
    echo "=== Installation Status ==="
    
    if [ -d "$INSTALL_HOME/ref_db" ]; then
        echo "Databases installed:"
        ls -la "$INSTALL_HOME/ref_db/"
    else
        echo "No databases found in $INSTALL_HOME/ref_db"
    fi
    
    echo ""
    
    if [ -d "$ENVDIR" ]; then
        echo "Environments installed:"
        ls -la "$ENVDIR/"
    else
        echo "No environments found in $ENVDIR"
    fi
    
    echo ""
    
    if [ -f "$INSTALL_HOME/utility_local.db" ]; then
        echo "Registration database exists"
    else
        echo "No registration database found"
    fi
    
    echo ""
    echo "=== Configuration ==="
    echo ""
    echo "INSTALL_HOME: $INSTALL_HOME"
    echo "ENVDIR: $ENVDIR"
    echo "SOURCE: $SOURCE"
    echo "TAXDUMP: $TAXDUMP"
    
    if [ -n "$REQUEST_SEQ_FILE" ]; then
        echo "REQUEST_SEQ_FILE: $REQUEST_SEQ_FILE"
    fi
    
    echo ""
    echo "=== Software Versions ==="
    echo ""
    
    if [ -f "$INSTALL_HOME/software.tsv" ]; then
        cat "$INSTALL_HOME/software.tsv"
    else
        echo "No software registry found"
    fi
    
    echo ""
    
    if [ -f "$INSTALL_HOME/database.tsv" ]; then
        cat "$INSTALL_HOME/database.tsv"
    else
        echo "No database registry found"
    fi
    
    echo "---> Check complete!"
}

# Function to re-register databases
run_register() {
    echo "---> Re-registering TELE-Vir databases..."
    
    cd /opt/televir-repo
    
    /opt/venv/bin/python main.py \
    --docker \
    --seqdl \
    --soft \
    --partial \
    --test
    
    echo "---> Registration complete!"
}

# Function to query source configuration
run_sources() {
    cd /opt/televir-repo/install_scripts
    /opt/venv/bin/python sources_cli.py "${@:2}"
}

# Function to build protein metadata
run_metadata() {
    echo "---> Running TELE-Vir protein metadata..."
    cd /opt/televir-repo
    /opt/venv/bin/python main.py metadata "${@:2}"
}

# Function to display GUI status
run_status() {
    echo "---> Starting TELE-Vir Status GUI..."
    cd /opt/televir-repo
    /opt/venv/bin/python main.py status
}

# Function to query accession databases
run_accession() {
    cd /opt/televir-repo/install_scripts
    /opt/venv/bin/python accession_db_cli.py "${@:2}"
}

# Main command handler
case "$1" in
    move)
        echo "---> Command: move (install to volume mount)"
        echo "     Repository: /opt/televir-repo (in image)"
        echo "     Data: $INSTALL_HOME (mounted volume)"
        run_install
    ;;
    install)
        echo "---> Command: install (in-place installation)"
        echo "     Repository: /opt/televir-repo (in image)"
        echo "     Data: $INSTALL_HOME (internal)"
        run_install
    ;;
    update)
        echo "---> Command: update (rebuild databases)"
        echo "     This will rebuild all databases in the existing installation"
        run_update
    ;;
    check)
        echo "---> Command: check (verify installation)"
        echo "     This will display the current installation status"
        run_check
    ;;
    register)
        echo "---> Command: register (re-register databases)"
        echo "     This will re-register databases (useful after manual DB updates)"
        run_register
    ;;
    sources)
        echo "---> Command: sources (query source configuration)"
        run_sources "$@"
    ;;
    metadata)
        echo "---> Command: metadata (build protein accession metadata)"
        run_metadata "$@"
    ;;
    status)
        echo "---> Command: status (GUI status display)"
        echo "     This will display GUI with databases and software status"
        run_status
    ;;
    accession)
        echo "---> Command: accession (query accession databases)"
        run_accession "$@"
    ;;
    *)
        echo "Usage: $0 {move|install|update|check|register|sources|accession|metadata|status} [options]"
        echo ""
        echo "Commands:"
        echo "  move     - Install TELE-Vir (repo in image, data to volume)"
        echo "  install  - Install TELE-Vir (repo in image, data internal)"
        echo "  update   - Update existing installation (rebuild all databases)"
        echo "  check    - Verify installation status"
        echo "  register - Re-register databases (after manual changes)"
        echo "  sources  - Query source configuration (list databases, hosts, software)"
        echo "  accession - Query accession databases (summary, list, search, coverage)"
        echo "  metadata - Build protein accession metadata"
        echo "  status   - Display GUI status (databases and software)"
        echo ""
        echo "Directory Structure:"
        echo "  /opt/televir-repo  - Repository code (in image, not persisted)"
        echo "  /opt/televir       - Data directory (environments, databases)"
        echo "  /opt/televir/tools - CLI tools (sources_cli.py, accession_db_cli.py, load_sources.py)"
        echo ""
        echo "Environment variables:"
        echo "  INSTALL_HOME      - Data directory (default: /opt/televir)"
        echo "  ENVDIR            - Environments directory (default: /opt/televir/environments)"
        echo "  SOURCE            - Conda source script (default: /opt/conda/etc/profile.d/conda.sh)"
        echo "  TAXDUMP           - Taxdump file location (default: /opt/taxdump.tar.gz)"
        echo "  UPDATE            - Update mode (default: false)"
        echo "  REQUEST_SEQ_FILE  - Optional request sequences file"
        echo ""
        echo "Examples:"
        echo "  # Persist data to /data on host"
        echo "  docker run -v /data:/opt/televir televir move"
        echo ""
        echo "  # Check installation status"
        echo "  docker run -v /data:/opt/televir televir check"
        echo ""
        echo "  # Query source configuration"
        echo "  docker run televir sources list all"
        echo "  docker run televir sources list databases -u"
        echo "  docker run televir sources get database kraken2 viral"
        echo "  docker run televir sources validate"
        echo ""
        echo "  # Build protein metadata"
        echo "  docker run -v /data:/opt/televir televir metadata"
        echo "  docker run -v /data:/opt/televir televir metadata --db uniref90"
        echo ""
        echo "  # Query accession databases"
        echo "  docker run -v /data:/opt/televir televir accession summary"
        echo "  docker run -v /data:/opt/televir televir accession list"
        echo "  docker run -v /data:/opt/televir televir accession search <accession>"
        echo "  docker run -v /data:/opt/televir televir accession coverage"
        echo "  docker run -v /data:/opt/televir televir accession coverage --missing"
        echo "  docker run -v /data:/opt/televir televir accession export --dbs refseq_prot -o output.tsv"
        echo ""
        echo "  # Display GUI status"
        echo "  docker run -v /data:/opt/televir televir status"
        exit 1
    ;;
esac
