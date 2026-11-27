// Parameters
// Database Locations
params.mobDB = "$workDir/databases/mobDB"
params.card_json = "$workDir/databases"
params.virulencefinderDB = "$workDir/databases/virlencefinder_db"
params.prokkaDB = "$workDir/databases/prokka_db"
params.iceberg = "$workDir/databases/iceberg"
params.phaster = "$workDir/databases/phaster"
params.bacmet2DB = "$workDir/databases/bacmet2_abricate_db"
params.baktaDB = "$workDir/databases/bakta_db"
// Bakta database flavour: 'light' (~1.5 GB) or 'full' (~40 GB, recommended for production)
params.bakta_db_type = "light"
// Optional: a db.tar.xz / db-light.tar.xz already downloaded elsewhere (skips the download)
params.bakta_db_tarball = ""
// Optional: host CA bundle for networks whose firewall re-signs HTTPS traffic
// (e.g. /etc/pki/tls/certs/ca-bundle.crt on RHEL, /etc/ssl/certs/ca-certificates.crt on Debian)
params.ca_bundle = ""

// The CA bundle is staged into every download task as an input so the container
// can read it; [] when unset
def caBundle() {
    params.ca_bundle ? file(params.ca_bundle, checkIfExists: true) : []
}

// One line (keeps the script indentation intact) pointing wget/python
// (SSL_CERT_FILE, REQUESTS_CA_BUNDLE), curl/amrfinder (CURL_CA_BUNDLE) and git at the bundle
def caEnv(ca_bundle) {
    def ca = "\$PWD/${ca_bundle}"
    ca_bundle ? "export SSL_CERT_FILE=${ca} REQUESTS_CA_BUNDLE=${ca} CURL_CA_BUNDLE=${ca} GIT_SSL_CAINFO=${ca}" : ''
}

// Database download controls
params.download_mobDB = false
params.download_card_json = false
params.download_vfDB = false
params.download_prokkaDB = false
params.download_iceberg = false
params.download_phaster = false
params.download_bacmet2 = false
params.download_bakta = false
params.download_all = false
params.overwrite = false



process download_CARD_json {
    label "RGI"
    publishDir params.card_json, mode: 'move', overwrite: true, enabled: !workflow.stubRun

    input:
    path ca_bundle

    output:
    stdout emit: stdout
    path 'card.json', emit: json

    script:
    """
    ${caEnv(ca_bundle)}
    echo "Downloading CARD json"
    wget https://card.mcmaster.ca/latest/data
    tar -xvf data ./card.json
    """
    stub: 
    """
    echo Data! > ./card.json
    """
    
}
process download_virulencefinder_database {

    publishDir params.card_json, mode: 'move', overwrite: true, enabled: !workflow.stubRun

    input:
    path ca_bundle

    output:
    path "virulencefinder_db/*"
    
    script:   
    """
    ${caEnv(ca_bundle)}
    git clone https://bitbucket.org/genomicepidemiology/virulencefinder_db/
    """
    stub:
    """
    mkdir virulencefinder_db
    touch virulencefinder_db/virulence.txt
    """
}

process download_MOB_database {
    label "MOB"
    publishDir params.mobDB, mode: 'move', overwrite: true, enabled: !workflow.stubRun

    input:
    path ca_bundle

    output:
    path "*"

    script:
    """ 
    ${caEnv(ca_bundle)}
    mob_init --database_directory '.'
    """
    stub:
    """
    touch status.txt
    """
}

process download_prokka_database {
    label 'db_download'
    label 'process_low'
    publishDir params.prokkaDB, mode: 'move', overwrite: true, enabled: !workflow.stubRun

    input:
    path ca_bundle

    output:
    file "*"

    script:
    """
    ${caEnv(ca_bundle)}
    # download prokka additional database
    wget --tries=10 https://ftp.ncbi.nlm.nih.gov/hmm/TIGRFAMs/release_15.0/TIGRFAMs_15.0_HMM.LIB.gz
    gzip -d TIGRFAMs_15.0_HMM.LIB.gz
    mv TIGRFAMs_15.0_HMM.LIB TIGRFAMs_15.0.hmm
    wget --tries=10 https://ftp.ncbi.nlm.nih.gov/hmm/current/hmm_PGAP.LIB -O PGAP_NCBI.hmm
    """
    stub:
    """
    touch status.txt
    """
}
process download_phaster_database {
    label 'db_download'
    label 'process_low'
    publishDir params.phaster, mode: 'move', overwrite: true, enabled: !workflow.stubRun

    input:
    path ca_bundle

    output:
    file "*"

    script:
    """
    ${caEnv(ca_bundle)}
    wget --tries=10 -O phast_prot.fasta http://phaster.ca/downloads/prophage_virus.db
    awk -v db=PHAST '/>/{ split(\$0,a,"|"); split(a[5],gene," \\\\["); all=\$0; \$0=">" db "~~~" gene[1] "~~~" a[4]"~~~" "PHAST_" a[2] "~~~" all }1' phast_prot.fasta | \\
        sed -e 's/ >/ /g' -e 's/~ /~/g' | \\
        awk -F "~~~" ' { if (\$0 ~ />/) { gsub(" ", "_", \$2); print \$1 "~~~" \$2 "~~~" \$3 "~~~" \$4 "~~~" \$5 } else { print \$0 }}' | \\
        awk -F "~~~" ' { if (\$0 ~ />/) { gsub("-", "_", \$2); print \$1 "~~~" \$2 "~~~" \$3 "~~~" \$4 "~~~" \$5 } else { print \$0 }}' | \\
        sed -e 's/~~~>/~~~/g' > sequences && \\
        rm phast_prot.fasta && \\
        diamond makedb --in sequences -d diamond && \\
        makeblastdb -in sequences -title 'PHAST' -dbtype prot -logfile /dev/null
    """
    stub:
    """
    touch status.txt
    """
}
process download_iceberg_database {
    label 'db_download'
    label 'process_low'
    publishDir params.iceberg, mode: 'move', overwrite: true, enabled: !workflow.stubRun

    input:
    path ca_bundle

    output:
    file "*"

    script:
    """
    ${caEnv(ca_bundle)}
    # download iceberg database (nt)
    wget --tries=10 https://bioinfo-mml.sjtu.edu.cn/ICEberg2/download/ICE_seq_experimental.fas
    awk -v db=ICEberg '/>/{ split(\$0,a,"|"); all=\$0; \$0=">" db "~~~" "ICE_" a[2] "~~~" a[5] "~~~" a[3] "~~~" all }1' ICE_seq_experimental.fas | \\
        sed -e 's/~~~>/~~~/g' > sequences && \\
        rm ICE_seq_experimental.fas && \\
        makeblastdb -in sequences -title 'iceberg' -dbtype nucl -logfile /dev/null

    # download iceberg database (aa)
    wget --tries=10 https://bioinfo-mml.sjtu.edu.cn/ICEberg2/download/ICE_aa_experimental.fas
    awk \\
        -v db=ICEberg \\
        '/>/{ split(\$0,col," "); split(col[1],a,"[|]"); split(col[2],b,"[|]"); split(\$0,c,"[|]"); all=\$0; \$0=">" db "~~~" "ICE_" a[2] "~~~" b[4] "~~~" c[6] "~~~" all }1' \\
        ICE_aa_experimental.fas | \\
    awk -F '\\\\]' \\
        '{ 
            if (\$0 ~ />/) { 
                gsub(" ","_",\$1); gsub("_\\\\[","_",\$1); gsub("~_","~",\$1); print \$1,\$2 "]"
            } 
            else { print \$0 }
        }' | \\
    sed 's/ ~~~>/~~~/g' | \\
    sed -e 's/ /_/g' > proteins && \\
    diamond makedb --in proteins -d diamond && \\
    makeblastdb -in proteins -title 'iceberg' -dbtype prot -logfile /dev/null && \\
    rm ICE_aa_experimental.fas
    """
    stub:
    """
    touch status.txt
    """
}
workflow download_CARD_WF {
        
    // If the JSON does not exist, simply download it: 
    if ( !file(params.card_json).exists() ){
        println "Downloading CARD json file, please wait"
        download_CARD_json(caBundle())
    // But, if it DOES exist:
    } else {
        // Has overwrite flag been set?
        // If YES: download it
        if ( params.overwrite ){
            println "WARNING: file at $params.card_json detected, overwriting!"
            download_CARD_json(caBundle())
        // But if NO: skip
        } else {
            println(
                "WARNING: file at $params.card_json detected, " + 
                "but overwrite set to $params.overwrite, skipping")
        }
    }
}


workflow download_MOB_WF {
    
    mobDB_dir = file(params.mobDB)
    // If the MOB database does not exist, simply download it: 
    if ( !mobDB_dir.exists() ){
        println "Downloading MOB-suite databases, please wait"
        download_MOB_database(caBundle())
    // But, if it DOES exist:
    } else {
        // Is the directory empty?
        if ( mobDB_dir.isEmpty() ){
        // If EMPTY: download it:
            println "Downloading MOB-suite databases, please wait"
            download_MOB_database(caBundle())
        // But if the directory is not empty:
        } else { 
            // Has overwrite flag been set?
            // If YES: download it
            if ( params.overwrite ){
                println (
                    "WARNING: Contents of $params.mobDB detected, " +
                    "overwriting!")
                download_MOB_database(caBundle())
            // But if NO: skip
            } else {
                println(
                    "WARNING: Contents of $params.mobDB detected " +
                    "but overwrite set to $params.overwrite, skipping" )
            }       
        }
    }

}

workflow download_PROKKA_WF{
    prokkaDB_dir = file (params.prokkaDB)
    if ( !prokkaDB_dir.exists() ){
        println "Downloading Prokka database, please wait"
        download_prokka_database(caBundle())
    // But, if it DOES exist:
    } else {
        // Is the directory empty?
        if ( prokkaDB_dir.isEmpty() ){
        // If EMPTY: download it:
            println "Downloading  Prokka database, please wait"
            download_prokka_database(caBundle())
        // But if the directory is not empty:
        } else {
            // Has overwrite flag been set?
            // If YES: download it
            if ( params.overwrite ){
                println (
                    "WARNING: Contents of $params.prokkaDB detected, " +
                    "overwriting!")
                download_prokka_database(caBundle())
            // But if NO: skip
            } else {
                println(
                    "WARNING: Contents of $params.prokkaDB detected " +
                    "but overwrite set to $params.overwrite, skipping" )
            }
        }
    }


}
workflow download_ICEBERG_WF{
    icebergDB_dir = file (params.iceberg)
    if ( !icebergDB_dir.exists() ){
        println "Downloading Iceberg database, please wait"
        download_iceberg_database(caBundle())
    // But, if it DOES exist:
    } else {
        // Is the directory empty?
        if ( icebergDB_dir.isEmpty() ){
        // If EMPTY: download it:
            println "Downloading  Iceberg database, please wait"
            download_iceberg_database(caBundle())
        // But if the directory is not empty:
        } else {
            // Has overwrite flag been set?
            // If YES: download it
            if ( params.overwrite ){
                println (
                    "WARNING: Contents of $params.iceberg detected, " +
                    "overwriting!")
                download_iceberg_database(caBundle())
            // But if NO: skip
            } else {
                println(
                    "WARNING: Contents of $params.iceberg detected " +
                    "but overwrite set to $params.overwrite, skipping" )
            }
        }
    }


}
workflow download_PHASTER_WF{
    phasterDB_dir = file (params.phaster)
    if ( !phasterDB_dir.exists() ){
        println "Downloading Phaster database, please wait"
        download_phaster_database(caBundle())
    // But, if it DOES exist:
    } else {
        // Is the directory empty?
        if ( phasterDB_dir.isEmpty() ){
        // If EMPTY: download it:
            println "Downloading  Phaster database, please wait"
            download_phaster_database(caBundle())
        // But if the directory is not empty:
        } else {
            // Has overwrite flag been set?
            // If YES: download it
            if ( params.overwrite ){
                println (
                    "WARNING: Contents of $params.phaster detected, " +
                    "overwriting!")
                download_phaster_database(caBundle())
            // But if NO: skip
            } else {
                println(
                    "WARNING: Contents of $params.phaster detected " +
                    "but overwrite set to $params.overwrite, skipping" )
            }
        }
    }


}

workflow download_VF_WF {

    vfDB_dir = file(params.virulencefinderDB)
    // If the Virulencefinder database does not exist, simply download it:
    if ( !vfDB_dir.exists() ){
        println "Downloading Virulencefinder database, please wait"
        download_virulencefinder_database(caBundle())
    // But, if it DOES exist:
    } else {
        // Is the directory empty?
        if ( vfDB_dir.isEmpty() ){
        // If EMPTY: download it:
            println "Downloading  virulence finder database, please wait"
            download_virulencefinder_database(caBundle())
        // But if the directory is not empty:
        } else {
            // Has overwrite flag been set?
            // If YES: download it
            if ( params.overwrite ){
                println (
                    "WARNING: Contents of $params.virulencefinderDB detected, " +
                    "overwriting!")
                download_virulencefinder_database(caBundle())
            // But if NO: skip
            } else {
                println(
                    "WARNING: Contents of $params.virulencefinderDB detected " +
                    "but overwrite set to $params.overwrite, skipping" )
            }
        }
    }

}

process download_bacmet2_database {
    label "ABRICATE"
    publishDir params.bacmet2DB, mode: 'move', overwrite: true, enabled: !workflow.stubRun

    input:
    path ca_bundle

    output:
    path "bacmet2_confirmed/"
    path "bacmet2_predicted/"

    script:
    """
    ${caEnv(ca_bundle)}
    # BacMet2 confirmed (experimentally verified) database
    mkdir -p bacmet2_confirmed
    wget --tries=10 -O bacmet2_confirmed/sequences \\
        http://bacmet.biomedicine.gu.se/download/BacMet2_EXP_database.fasta

    # BacMet2 predicted database (gzipped)
    mkdir -p bacmet2_predicted
    wget --tries=10 -O bacmet2_predicted.fasta.gz \\
        http://bacmet.biomedicine.gu.se/download/BacMet2_predicted_database.fasta.gz
    gunzip -c bacmet2_predicted.fasta.gz > bacmet2_predicted/sequences

    # Build BLAST indexes for both databases
    abricate --setupdb --datadir .
    """
    stub:
    """
    mkdir -p bacmet2_confirmed bacmet2_predicted
    touch bacmet2_confirmed/sequences bacmet2_predicted/sequences
    """
}

workflow download_BACMET2_WF {
    bacmet2DB_dir = file(params.bacmet2DB)
    if ( !bacmet2DB_dir.exists() || bacmet2DB_dir.isEmpty() ){
        println "Downloading BacMet2 databases for abricate, please wait"
        download_bacmet2_database(caBundle())
    } else {
        if ( params.overwrite ){
            println (
                "WARNING: Contents of $params.bacmet2DB detected, " +
                "overwriting!")
            download_bacmet2_database(caBundle())
        } else {
            println(
                "WARNING: Contents of $params.bacmet2DB detected " +
                "but overwrite set to $params.overwrite, skipping" )
        }
    }
}

process download_bakta_database {
    label "BAKTA"
    publishDir params.baktaDB, mode: 'move', overwrite: true, enabled: !workflow.stubRun

    input:
    path tarball
    path ca_bundle

    output:
    path "*"

    script:
    """
    ${caEnv(ca_bundle)}

    if [ -n "${tarball}" ]; then
        db_tar="${tarball}"
    else
        # 'bakta_db download' makes a single attempt and fails if the connection
        # drops, so fetch the tarball with wget (retries + resume) instead, using
        # the same Zenodo record and MD5 that bakta_db would pick
        read url md5 < <(python -c "
    import json, urllib.request, bakta
    versions = json.load(urllib.request.urlopen('https://raw.githubusercontent.com/oschwengers/bakta/main/db-versions.json'))
    v = max((v for v in versions if v['major'] == bakta.__db_schema_version__), key=lambda v: v['minor'])
    light = '${params.bakta_db_type}' == 'light'
    print('https://zenodo.org/records/' + v['record'] + '/files/' + ('db-light' if light else 'db') + '.tar.xz', v['md5-light' if light else 'md5'])
    ")
        db_tar=\$(basename "\$url")
        echo "Downloading \$url"
        wget --tries=50 --waitretry=30 --retry-connrefused --read-timeout=120 \\
            --continue --progress=dot:giga -O "\$db_tar" "\$url"
        echo "\$md5  \$db_tar" | md5sum -c -
    fi

    # Same steps as 'bakta_db install', done directly because that command
    # requires the tarball to keep its original name (db.tar.xz / db-light.tar.xz).
    # Unpack, flatten db/ or db-light/ so that params.baktaDB points straight at
    # the directory holding version.json, then update the AMRFinderPlus DB in it
    mkdir bakta_tmp
    tar -xf "\$db_tar" -C bakta_tmp
    mv bakta_tmp/*/* .
    rm -rf bakta_tmp
    [ -n "${tarball}" ] || rm -f "\$db_tar"
    amrfinder_update --force_update --database amrfinderplus-db
    """
    stub:
    """
    # marked as a stub so pipeline.nf refuses to use it as a real database
    echo '{"stub": true, "major": 6, "minor": 0, "type": "${params.bakta_db_type}"}' > version.json
    """
}

workflow download_BAKTA_WF {
    baktaDB_dir = file(params.baktaDB)
    if ( !baktaDB_dir.exists() || baktaDB_dir.isEmpty() ){
        println "Downloading Bakta ${params.bakta_db_type} database, please wait"
        download_bakta_database(
                params.bakta_db_tarball ? file(params.bakta_db_tarball, checkIfExists: true) : [],
                caBundle())
    } else {
        if ( params.overwrite ){
            println (
                "WARNING: Contents of $params.baktaDB detected, " +
                "overwriting!")
            download_bakta_database(
                params.bakta_db_tarball ? file(params.bakta_db_tarball, checkIfExists: true) : [],
                caBundle())
        } else {
            println(
                "WARNING: Contents of $params.baktaDB detected " +
                "but overwrite set to $params.overwrite, skipping" )
        }
    }
}

workflow {

    def DL_mob     = params.download_all || params.download_mobDB
    def DL_card    = params.download_all || params.download_card_json
    def DL_vfdb    = params.download_all || params.download_vfDB
    def DL_prokka  = params.download_all || params.download_prokkaDB
    def DL_iceberg = params.download_all || params.download_iceberg
    def DL_phast   = params.download_all || params.download_phaster
    def DL_bacmet2 = params.download_all || params.download_bacmet2
    def DL_bakta   = params.download_all || params.download_bakta

    log.info """
    Download Databases
    -------------------
    MOB-suite databases: ${DL_mob}
    CARD json: ${DL_card}
    Virulencefinder database: ${DL_vfdb}
    Prokka database: ${DL_prokka}
    Iceberg database: ${DL_iceberg}
    Phaster database: ${DL_phast}
    BacMet2 abricate databases: ${DL_bacmet2}
    Bakta database (${params.bakta_db_type}): ${DL_bakta}
    """.stripIndent(true)

    if ( DL_card ){
        download_CARD_WF()
    }
    if ( DL_mob ){
        download_MOB_WF()
    }
    if ( DL_vfdb ){
        download_VF_WF()
    }
    if ( DL_prokka ){
        download_PROKKA_WF()
    }
    if ( DL_iceberg ){
        download_ICEBERG_WF()
    }
    if ( DL_phast ){
        download_PHASTER_WF()
    }
    if ( DL_bacmet2 ){
        download_BACMET2_WF()
    }
    if ( DL_bakta ){
        download_BAKTA_WF()
    }
}



