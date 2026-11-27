// Pipeline input parameters
params.contigs = ""

// Database Locations
params.mobDB = "$workDir/databases/mobDB"
params.card_json = "$workDir/databases/card.json"
params.virulencefinderDB = "$workDir/databases/virulencefinder_db"
params.icebergDB = "$workDir/databases/iceberg"
params.prokkaDB = "$workDir/databases/prokka_db"
params.bacmet2DB = "$workDir/databases/bacmet2_abricate_db"
params.phasterDB = "$workDir/databases/phaster"
params.baktaDB = "$workDir/databases/bakta_db"

// Genome annotation tool: 'prokka' or 'bakta'
params.annotator = "prokka"

// BLAST parameters for MGE detection
params.blast_MGEs_minid  = 35
params.blast_MGEs_mincov = 80


// Full RGI or on plasmids only?
params.plasmids_only = false

// Output for results
params.outDir = "$launchDir/results"

// Process parameters
params.num_threads = 1

// Parameters for StarAMR
params.species = "Escherichia coli"
// Parameters to activate ectyper
params.ectyper = false
// Parameters to activate sistr
params.sistr = false
// Parameters for vfinder database 
params.vfinder = ""
// Parameters to activate kleborate
//params.kleborate = false
// Parameters to accept mikrokondo mobsuite
params.mob_recon_dir = ""
params.mob_suffix = "contig_report.mob.recon.annotation.filled.txt"
// Parameters to accept mikrokondo ectyper results
params.ectyper_dir = ""
params.ectyper_suffix = "output.ectyper.subtyping.tsv"
// Parameters to accept mikrokondo sistr results
params.sistr_dir = ""
params.sistr_suffix = "sistr.subtyping.tab"
// Parameters to accept mikrokondo kleborate results
params.kleborate_dir = ""
params.kleborate_suffix = "kleborate.results.subtyping.txt"
// Parameters to accept mikrokondo staramr results
params.staramr_dir = ""
params.staramr_suffix = "detailed_summary.staramr.annotation.tsv"
// Help
params.help = false

//def staticKleborate = params.kleborate

// Returns a problem description if a database file is missing or empty
// (stub runs of download_databases.nf used to leave empty placeholders)
def checkDbFile(path, what, flag) {
    def f = file(path)
    if (!f.exists() || f.size() == 0) {
        return "  - ${what}: '${path}' is missing or empty (re-download with --${flag} true)"
    }
    return null
}

def helpMessage() { 

    log.info """
        Usage: 
        nextflow run pipeline.nf \\
            -profile [conda|docker] \\
            --contigs "path/to/contigs/*.fasta"

        Options:
          --contigs         PATH to contigs to run the pipeline on. Multiple 
                            files can be specified using bash globs.
          --mobDB           PATH to the DIRECTORY of the MOB-suite databases
          --card_json       PATH to CARD's card.json file.
          --annotator       Genome annotation tool: 'prokka' or 'bakta'.
                            Default: prokka
          --baktaDB         PATH to the Bakta database DIRECTORY (the one
                            containing version.json). Required with
                            --annotator bakta.
          --plasmids_only   Run RGI only on contigs identified as plasmids, thus
                            ignoring any chromosomal AMR determinants.
          --outDir          DIRECTORY to link results to.
          --num_threads     Number of threads to use in downstream processes, 
                            per sample.
	  --species	    Species for starAMR samplesheet.
          --ectyper         if used it will  serotype E.coly .Default=false 
          --sistr           if used it will serotype Salmonella.If used make sure to 
                            use parameter 'species'. Default=false
          --vfinder         Use one or more of vfinder available databases: listeria,
                            s.aureus_exoenzyme, s.aureus_hostimm, s.aureus_toxin,
                            stx, virulence_ecoli, virulence_ent, virulence_entfm.
          --mob_recon_dir   PATH to directory of pre-computed MOB-suite results
                            (e.g. from mikrokondo). Skips running mob_recon.
          --mob_suffix      File suffix for MOB-suite contig reports.
                            Default: contig_report.mob.recon.annotation.filled.txt
          --ectyper_dir     PATH to directory of pre-computed ECTyper results
                            (e.g. from mikrokondo). Skips running ectyper.
                            Expected layout: <ectyper_dir>/<sample>/<sample>.<ectyper_suffix>
          --ectyper_suffix  File suffix for ECTyper output files.
                            Default: output.ectyper.subtyping.tsv
          --sistr_dir       PATH to directory of pre-computed SISTR results
                            (e.g. from mikrokondo). Skips running sistr.
                            Expected layout: <sistr_dir>/<sample>.<sistr_suffix>
          --sistr_suffix    File suffix for SISTR output files.
                            Default: sistr.subtyping.tab
          --kleborate_dir   PATH to directory of pre-computed Kleborate results
                            (e.g. from mikrokondo). Skips running kleborate.
                            Expected layout: <kleborate_dir>/<sample>.<kleborate_suffix>
          --kleborate_suffix File suffix for Kleborate output files.
                            Default: kleborate.results.subtyping.txt
          --staramr_dir     PATH to directory of pre-computed StarAMR results
                            (e.g. from mikrokondo). Skips running staramr.
                            Expected layout: <staramr_dir>/<sample>/<sample>.<staramr_suffix>
          --staramr_suffix  File suffix (anchor) for StarAMR detailed summary files.
                            Default: detailed_summary.staramr.annotation.tsv

    """.stripIndent(true)
}


// Note: what happens if these files are not generated?, e.g., with
// optional flag?


process runStarAMR {
    label "STARAMR"
    publishDir { "${params.outDir}/$sample/STARAMR" }

    input:
    tuple val(sample), path(contigs)
    

    output:
    tuple val(sample), path("out/results.xlsx")          , emit: results_xlsx
    tuple val(sample), path("out/detailed_summary.tsv")  , emit: summary_tsv
    tuple val(sample), path("out/resfinder.tsv")         , emit: resfinder_tsv
    tuple val(sample), path("out/plasmidfinder.tsv")     , emit: plasmidfinder_tsv
    tuple val(sample), path("out/mlst.tsv")              , emit: mlst_tsv
    tuple val(sample), path("out/settings.txt")          , emit: settings_txt
    tuple val(sample), path("out/pointfinder.tsv")       , emit: pointfinder_tsv, optional: true 

    script:
    """
    if [ -d "out" ]; then
	    rm -r "out"
            echo "Directory 'out' removed."
    fi
    staramr search -o out  $contigs  
    """
    stub:
    """
    mkdir out
    touch out/results.xlsx \
      out/detailed_summary.tsv \
      out/resfinder.tsv \
      out/plasmidfinder.tsv \
      out/mlst.tsv \
      out/settings.txt \
      out/pointfinder.tsv
    """
}
process run_ectyper {
    label "ECTYPER"
    errorStrategy 'ignore'
    publishDir { "${params.outDir}/$sample/ECTYPER" }

    input:
    tuple val(sample), path(contigs), val(flag)
    output:
    tuple val(sample), path("out/output.tsv"), emit: ectyper_tsv    
    script:
    """
    mkdir temp_db
    cp ${contigs} ${sample}.fna
    ectyper -i ${sample}.fna --pathotype  -o out
    """
    stub:
    """
    mkdir -p out
    echo -e "Isolate\tSerotype" > out/output.tsv
    echo -e "${sample}\tO157:H7" >> out/output.tsv
    """
}
process run_kleborate {
    label "KLEBORATE"
    publishDir { "${params.outDir}/$sample/KLEBORATE" }

    input:
    tuple val(sample), path(contigs), val(flag)
    
    output:
    tuple val(sample), path("out/*",optional: true), emit: keblorate_txt
    script:
    """
    mkdir -p out
    kleborate -a $contigs -o out -p "$flag" || true
    if [ -z "\$(ls -A out)" ]; then
        echo "No result for $sample" > out/${sample}_kleborate.txt
    fi
    """
    stub:
    """
    mkdir -p out
    echo "This is a stub result for sample: $sample" > out/${sample}_kleborate.txt
    """
}
process run_prokka{
    label "PROKKA"
    publishDir { "${params.outDir}/$sample/PROKKA" }
    cpus params.num_threads
    
    input:
    tuple val(sample), path(contigs)
    output:
    tuple val(sample), path("annotation/${sample}.gff"), emit: gff
    tuple val(sample), path("annotation/${sample}.gbk"), emit: gbk
    tuple val(sample), path("annotation/${sample}.fna"), emit: genome
    tuple val(sample), path("annotation/${sample}.faa"), emit: proteins
    tuple val(sample), path("annotation/${sample}.ffn"), emit: genes
    script:
    """
    #!/usr/bin/env bash
     
    dbs_dir=\$(prokka --listdb 2>&1 >/dev/null |  grep "databases in" | cut -f 4 -d ":" | tr -d " ") ;
    cp -r \$dbs_dir prokka_db
    cp ${params.prokkaDB}/PGAP_NCBI.hmm prokka_db/hmm
    ( cd  prokka_db/hmm/ ; for i in *.hmm ; do hmmpress -f \$i ; done )
    awk '{ if (\$0 ~ />/) print substr(\$0,1,21) ; else print \$0 }' $contigs > cleaned_header.fasta
    prokka \\
        --dbdir prokka_db \\
        --outdir annotation \\
        --cpus $task.cpus \\
        --mincontiglen 200 \\
        --prefix ${sample} \\
        --genus '' \\
        --species '' \\
        --strain \"${sample}\" \\
        cleaned_header.fasta
    rm -r prokka_db
    """
    stub:
    """
    mkdir -p annotation
    echo "##gff-stub" > annotation/${sample}.gff
    echo "##gbk-stub" > annotation/${sample}.gbk
    echo ">genome-sequence-stub" > annotation/${sample}.fna
    echo ">protein-sequence-stub" > annotation/${sample}.faa
    echo ">gene-sequence-stub" > annotation/${sample}.ffn
    """
}
process run_bakta{
    label "BAKTA"
    publishDir { "${params.outDir}/$sample/BAKTA" }
    cpus params.num_threads

    input:
    tuple val(sample), path(contigs)
    // staged as an input so the container can see it on any filesystem
    path bakta_db
    output:
    tuple val(sample), path("annotation/${sample}.gff3"), emit: gff
    tuple val(sample), path("annotation/${sample}.gbff"), emit: gbk
    tuple val(sample), path("annotation/${sample}.fna") , emit: genome
    tuple val(sample), path("annotation/${sample}.faa") , emit: proteins
    tuple val(sample), path("annotation/${sample}.ffn") , emit: genes
    tuple val(sample), path("annotation/*")             , emit: all
    script:
    """
    # matplotlib/fontconfig need writable caches; \$HOME is often read-only in containers
    export MPLCONFIGDIR=\$PWD/.mplconfig
    export XDG_CACHE_HOME=\$PWD/.cache

    # --keep-contig-headers keeps the original contig names (NODE_x / contigN),
    # which merge.py relies on to join RGI and MOB-suite results
    bakta \\
        --db ${bakta_db} \\
        --output annotation \\
        --prefix ${sample} \\
        --threads $task.cpus \\
        --min-contig-length 200 \\
        --keep-contig-headers \\
        --skip-plot \\
        --tmp-dir . \\
        --force \\
        $contigs
    """
    stub:
    """
    mkdir -p annotation
    echo "##gff-stub" > annotation/${sample}.gff3
    echo "##gbk-stub" > annotation/${sample}.gbff
    echo ">genome-sequence-stub" > annotation/${sample}.fna
    echo ">protein-sequence-stub" > annotation/${sample}.faa
    echo ">gene-sequence-stub" > annotation/${sample}.ffn
    """
}
process run_refseq_masher{
    label "REFSEQ_MASHER"
    publishDir { "${params.outDir}/$sample/REFSEQ_MASHER" }
    input:
    tuple val(sample), path(genome)

    output:
    tuple val(sample), path("refseq_masher_results.txt"), emit: results
    tuple val(sample), path("kleborate_flag.txt"), emit: flag

    script:
    """

    # Run tool
    refseq_masher \\
      -vv matches \\
      --top-n-results 10 \\
      --output-type tab \\
      $genome > refseq_masher_results.txt
      awk 'BEGIN {FS="\\t"}
         NR==2 {h[1]=\$2}
         NR==3 {h[2]=\$2}
         NR==4 {h[3]=\$2}
         END {
           hit=h[1]

           for (i=1; i<=3; i++) {
             if (h[i] ~ /Escherichia coli|Klebsiella pneumoniae|Klebsiella quasipneumoniae|Klebsiella variicola|Klebsiella oxytoca|Klebsiella michiganensis|Klebsiella grimontii|Klebsiella pasteurii|Klebsiella huaxiensis|Salmonella enterica|Salmonella bongori/) {
               hit=h[i]; break
             }
           }

           if (hit ~ /Klebsiella pneumoniae|Klebsiella quasipneumoniae|Klebsiella variicola/) print "kpsc"
           else if (hit ~ /Klebsiella oxytoca|Klebsiella michiganensis|Klebsiella grimontii|Klebsiella pasteurii|Klebsiella huaxiensis/) print "kosc"
           else if (hit ~ /Escherichia coli/) print "virulence_ecoli"
           else if (hit ~ /Salmonella enterica/) print "Salmonella enterica"
           else if (hit ~ /Salmonella bongori/) print "Salmonella bongori"
           else print "none"

           print "Debug: h1=" h[1] " | h2=" h[2] " | h3=" h[3] " | chosen=" hit > "/dev/stderr"
         }' refseq_masher_results.txt > kleborate_flag.txt
    """
    stub:
    """
    
    case "${sample}" in
        SRR26893262*)
            echo -e "rank\\tname\\tscore" > refseq_masher_results.txt
            echo -e "1\\tSalmonella enterica\\t100" >> refseq_masher_results.txt
            echo "Salmonella enterica" > kleborate_flag.txt
            ;;
        SRR32114460*)
            echo -e "rank\\tname\\tscore" > refseq_masher_results.txt
            echo -e "1\\tKlebsiella pneumoniae\\t100" >> refseq_masher_results.txt
            echo "kpsc" > kleborate_flag.txt
            ;;
        SRR32428968*)
            echo -e "rank\\tname\\tscore" > refseq_masher_results.txt
            echo -e "1\\tEscherichia coli\\t100" >> refseq_masher_results.txt
            echo "virulence_ecoli" > kleborate_flag.txt
            ;;
        SRR24127505*)
           echo -e "rank\\tname\\tscore" > refseq_masher_results.txt
           echo -e "1\\tKlebsiella oxytoca\\t100" >> refseq_masher_results.txt
           echo "kosc" > kleborate_flag.txt
           ;;
        *)
           echo -e "rank\\tname\\tscore" > refseq_masher_results.txt
           echo -e "1\\tEnterobacter\\t100" >> refseq_masher_results.txt
           echo "none" > kleborate_flag.txt
           ;;
    esac
    """
    

}

process run_sistr {
    label "SISTR"
    publishDir { "${params.outDir}/$sample/SISTR" }

    input:
    tuple val(sample), path(contigs), val(flag)
    output:
    tuple val(sample), path("sistr.tab"), emit: sistr_tsv
    script:
    """
    sistr -i $contigs "$flag" -o sistr -f tab
    """
    stub:
    """
    echo -e "genome\tserovar\tantigen\tcgmlst_ST\n$sample\tEnteritidis\t1,9,12:g,m:-\t1234" > sistr.tab
    """
}
process run_abricate {
    label "ABRICATE"
    publishDir { "${params.outDir}/$sample/ABRICATE" }

    input:
    tuple val(sample), path(contigs)
    output:
    tuple val(sample), path("amr.vfdb.results.tsv"),              emit: vfdb_tsv
    tuple val(sample), path("amr.bacmet2_confirmed.results.tsv"), emit: bacmet2_confirmed_tsv
    tuple val(sample), path("amr.bacmet2_predicted.results.tsv"), emit: bacmet2_predicted_tsv
    script:
    """
    abricate $contigs --db vfdb > amr.vfdb.results.tsv
    abricate $contigs --db bacmet2_confirmed --datadir ${params.bacmet2DB} > amr.bacmet2_confirmed.results.tsv
    abricate $contigs --db bacmet2_predicted  --datadir ${params.bacmet2DB} > amr.bacmet2_predicted.results.tsv
    """
    stub:
    """
    echo -e "SEQUENCE\tGENE\t%IDENTITY\t%COVERAGE\tDATABASE" > amr.vfdb.results.tsv
    echo -e "$sample\tmock_gene\t99.8\t100.0\tvfdb" >> amr.vfdb.results.tsv
    cp amr.vfdb.results.tsv amr.bacmet2_confirmed.results.tsv
    cp amr.vfdb.results.tsv amr.bacmet2_predicted.results.tsv
    """
}

process run_virulencefinder {
    label "VFINDER"
    publishDir { "${params.outDir}/$sample/VIRULENCEFINDER" }

    input:
    tuple val(sample), path(contigs), val(flag)
    output:
    tuple val(sample), path("out/"), emit: vf_tsv
    
    script:
    """
    mkdir -p out
    # pip install --no-cache-dir --force-reinstall --upgrade "pandas>=2.2.2" "numpy>=2.2.0" "matplotlib>=3.9.2"
    virulencefinder.py -i "$contigs" -o "out" -d "$flag" -p $params.virulencefinderDB
    """
    stub:
    """
    mkdir -p out
    echo -e "Isolate ID\tGene\t%Identity\t%Coverage\tDatabase" > out/mock_virulencefinder.tsv
    echo -e "$sample\tmock_gene\t99.5\t98.7\t$flag" >> out/mock_virulencefinder.tsv
    """


}
process load_RGI_database { 
    label "RGI" 

    input:
    path card_json

    output:
    path 'localDB', type: "dir", emit: out

    script:
    """

    rgi load --local --card_json $card_json 

    """
    stub:
    """
    mkdir -p localDB
    echo "stubbed" > localDB/dummy.txt
    """

}

process run_iceberg {
    label 'misc'
    label 'process_low'
    publishDir { "${params.outDir}/$sample/ICEBERG" }
    cpus params.num_threads

    input:
    tuple val(sample), path(genes_aa), path(genome)
    output:
    tuple val(sample), path("${sample}_iceberg_blastp_onGenes.summary.txt") , emit: genes_summary
    tuple val(sample), path("${sample}_iceberg_blastp_onGenes.txt")         , emit: results
    tuple val(sample), path("${sample}_iceberg_blastn_onGenome.summary.txt"), emit: genome_summary
    tuple val(sample), path('*.txt'), emit: all

    script:
    """
    # ICEberg is a protein and nucleotide dabatase
    # In protein are the genes found inside ICEs
    # In nucleotide are the full-length ICEs
     python $projectDir/bin/run_blasts.py \\
        blastp \\
        --query $genes_aa \\
        --db ${params.icebergDB}/diamond.dmnd \\
        --minid 85 \\
        --mincov 85 \\
        --threads $task.cpus \\
        --out ${sample}_iceberg_blastp_onGenes.txt --2way | \\
    sed -e 's/GENE/ICEBERG_ID/g' > ${sample}_iceberg_blastp_onGenes.summary.txt ;
   
    ## Checking for full-length ICEs
    ### The blast db was throwing errors
    makeblastdb \\
        -dbtype nucl \\
        -in ${params.icebergDB}/sequences \\
        -out sequences ;
     python $projectDir/bin/run_blasts.py \\
        blastn \\
        --query $genome \\
        --db sequences \\
        --minid 0 \\
        --mincov 0 \\
        --threads ${task.cpus} \\
        --out ${sample}_iceberg_blastn_onGenome.txt | \\
    sed -e 's/GENE/ICEBERG_ID/g' > ${sample}_iceberg_blastn_onGenome.summary.txt ;
    """
    stub:
    """
    touch ${sample}_iceberg_blastp_onGenes.txt
    echo -e "ICEBERG_ID\\tidentity\\tcoverage" > ${sample}_iceberg_blastp_onGenes.summary.txt

    touch ${sample}_iceberg_blastn_onGenome.txt
    echo -e "ICEBERG_ID\\tidentity\\tcoverage" > ${sample}_iceberg_blastn_onGenome.summary.txt
    """    


}
process run_phaster {
    label 'misc'
    label 'process_low'
    publishDir { "${params.outDir}/$sample/PHASTER" }
    cpus params.num_threads

    input:
    tuple val(sample), path(genes_aa)

    output:
    tuple val(sample), path("${sample}_phaster_blastp_onGenes.summary.txt"), emit: genes_summary
    tuple val(sample), path("${sample}_phaster_blastp_onGenes.txt"),         emit: results
    tuple val(sample), path('*.txt'), emit: all

    script:
    """
    # PHAST has protein database
    python $projectDir/bin/run_blasts.py \\
        blastp \\
        --query $genes_aa \\
        --db ${params.phasterDB}/diamond.dmnd \\
        --minid ${params.blast_MGEs_minid} \\
        --mincov ${params.blast_MGEs_mincov} \\
        --threads $task.cpus \\
        --out ${sample}_phaster_blastp_onGenes.txt --2way | \\
    sed -e 's/GENE/PHASTER_ID/g' > ${sample}_phaster_blastp_onGenes.summary.txt
    """
    stub:
    """
    touch ${sample}_phaster_blastp_onGenes.txt
    echo -e "PHASTER_ID\\tidentity\\tcoverage" > ${sample}_phaster_blastp_onGenes.summary.txt
    """
}

process run_integron_finder{
    label "INTEGRON_FINDER"
    publishDir { "${params.outDir}/$sample/INTEGRON_FINDER" }
    cpus params.num_threads

    input:
    tuple val(sample), path(genome)

    output:
    tuple val(sample), path("*")                      , emit: all
    tuple val(sample), path("${sample}_integrons.gbk"), emit: gbk, optional: true
    path("integronfinder_version.txt")

    script:
    """
    # Get version
    integron_finder --version > integronfinder_version.txt ;

    # run tool
    integron_finder \\
        --local-max \\
        --func-annot \\
        --pdf \\
        --gbk \\
        --cpu $task.cpus \\
        $genome
    
    # move results
    mv Results_Integron_Finder_${sample}/* . ;
    rm -rf Results_Integron_Finder_${sample} ;
    
    # convert to gff if available
    for gbk in \$(ls *.gbk) ; do
        cat \$gbk >> ${sample}_integrons.gbk ;
    done
    """
    stub:
    """
    mkdir -p Results_Integron_Finder_${sample}
    touch Results_Integron_Finder_${sample}/dummy_output.txt
    touch ${sample}_integrons.gbk
    echo 'IntegronFinder vX.X.X' > integronfinder_version.txt
    """   




}
process run_island_path{
    label "ISLANDPATH"
    publishDir { "${params.outDir}/$sample/ISLAND_PATH" }
    cpus params.num_threads

    input:
    tuple val(sample), path("annotation.gbk")

    output:
    tuple val(sample), path("${sample}_predicted_GIs.bed"), emit: results
    script:
    """
    # Split genbank files
    splitgenbank.pl annotation.gbk && rm annotation.gbk ;

    # Run islandpath in each
    touch ${sample}_predicted_GIs.bed ;
    for file in \$(ls *.gbk); do \
      touch \${file%%.gbk}_GIs.txt ;
      ( sed '/CDS.*::.*0/d' \$file | grep -q "CDS" ) && \\
          islandpath \\
          \$file \\
          \${file%%.gbk}_GIs.txt 2> dimob.err ;
          name="\${file%%.gbk}" ;
          awk -v contig=\$name 'BEGIN { FS = "\\t"; OFS="\\t" } { print contig,\$2,\$3 }' \${file%%.gbk}_GIs.txt >> ${sample}_predicted_GIs.bed ;
        done
    """
    stub:
    """
    touch ${sample}_predicted_GIs.bed
    echo -e "${sample}\t0\t1000" > ${sample}_predicted_GIs.bed
    """


}
process run_digis{
    label 'misc'
    label 'process_low'
    publishDir { "${params.outDir}/$sample/DIGIS" }
    cpus params.num_threads
    
    input:
    tuple val(sample), path(genome), path(genbank)
     
    output:
    tuple val(sample), path("digIS")                      , emit: all
    tuple val(sample), path("digIS/results/${sample}.gff"), emit: gff
    tuple val(sample), path("${sample}_IS.gff"), path("digIS/results/fastas/${sample}_IS.fa"), path("digIS/results/fastas/${sample}_IS.faa"), emit: gff_and_sequences

    script:
    """
    # run digIS
    conda run -n digIS python3 \$(which digIS_search.py) -i $genome -g $genbank -o digIS

    # parse digIS to get nucleotide and aminoacide
    # also put ids in uppercase
    # required for annotation merging and sqldb

   ## dir for fastas
   mkdir -p digIS/results/fastas ;

   ## save info in gff
   sed \\
     -e 's/id=/ID=/g' \\
     digIS/results/${sample}.gff > ${sample}_IS.gff ;
   
   # pip install --no-cache-dir --force-reinstall --upgrade "pandas>=2.2.2" "numpy>=2.2.0" "matplotlib>=3.9.2"
   ## get nucl sequences
   gff-toolbox \\
     convert \\
     -i ${sample}_IS.gff  \\
     -f fasta-nt \\
     --fasta $genome \\
     --fasta_features transposable_element > digIS/results/fastas/${sample}_IS.fa  ;
  
   ## get prot sequences
   gff-toolbox \\
     convert \\
     -i ${sample}_IS.gff  \\
     -f fasta-aa \\
     --fasta $genome \\
     --fasta_features transposable_element > digIS/results/fastas/${sample}_IS.faa ;
   """
   stub:
   """
   mkdir -p digIS/results/fastas
   touch digIS/results/${sample}.gff
   cp digIS/results/${sample}.gff ${sample}_IS.gff
   touch digIS/results/fastas/${sample}_IS.fa
   touch digIS/results/fastas/${sample}_IS.faa
   """
}
process run_RGI { 
    label "RGI"
    publishDir { "${params.outDir}/$sample/RGI" }
    cpus params.num_threads

    input:
    tuple val(sample), path(contigs)
    path local_DB

    output:
    tuple val(sample), path("rgi_results.txt"), emit: table
    tuple val(sample), path("rgi_results.json"), emit: json

    script: 
    """
    echo "plasmids only? $params.plasmids_only"
    rgi main \
        --local \
        --num_threads ${task.cpus} \
        --input_sequence $contigs \
        --alignment_tool DIAMOND \
        --output_file "rgi_results"

    """ 

    stub: 
    """
    touch rgi_results.txt
    touch rgi_results.json
    """
}

process concatenate_plasmid_seqs {

    input:
    tuple val(sample), path(plasmid_contigs)

    output:
    tuple val(sample), path("*.fasta"), emit: contigs

    script:
    """
    cat $plasmid_contigs > ${sample}.fasta

    """
}


process run_mobSuite {
    label "MOB"
    publishDir { "${params.outDir}/$sample" }
    cpus params.num_threads

    input: 
    tuple val(sample), path(contigs)

    output: 
    tuple val(sample), path("mobSuite/contig_report.txt"), 
      emit: contig_table
    tuple val(sample), path("mobSuite/plasmid*.fasta"), 
      emit: plasmid_fastas, optional: true
    tuple val(sample), path("mobSuite/mobtyper_results.txt"), 
      emit: typer, optional: true
    tuple val(sample), path("mobSuite/mge.report.txt"), 
      emit: mge, optional: true

    script:
    """

    mob_recon \
      --infile $contigs \
      --outdir mobSuite \
      --num_threads 1 \
      --force
    # Only fix predicted_mobility if mobtyper results exist
    if [ -f mobSuite/mobtyper_results.txt ]; then

    python << 'EOF'
    import pandas as pd

    contig="mobSuite/contig_report.txt"
    typer="mobSuite/mobtyper_results.txt"

    contig_df = pd.read_table(contig)
    typer_df = pd.read_table(typer)

    # Extract plasmid ID (AA047 etc)
    typer_df["primary_cluster_id"] = typer_df["sample_id"].str.split(":").str[-1]

    mobility_map = dict(zip(
       typer_df["primary_cluster_id"],
       typer_df["predicted_mobility"]
    ))

    # Fill predicted_mobility in contig_report
    if "primary_cluster_id" in contig_df.columns:
        contig_df["predicted_mobility"] = contig_df.apply(
            lambda r: mobility_map.get(r["primary_cluster_id"], r["predicted_mobility"]),
            axis=1
        )

    contig_df.to_csv(contig, sep="\\t", index=False)
    EOF

    else
       echo "No mobtyper_results.txt found — skipping mobility fix"
    fi

    """
    stub: 
    """
    mkdir -p mobSuite
    touch mobSuite/contig_report.txt
    touch mobSuite/chromosome.fasta
    """
}

process merge_tables {
    label "RGI"
    publishDir { "${params.outDir}/$sample/Merge" }
    cache false

    input:
    tuple val(sample), path(tables)

    output:
    path('merged_tables.csv'), emit: out

    script: 
    """
    echo "Contig report: ${tables[1]}"
    echo "RGI: ${tables[0]}"
    python $projectDir/bin/merge.py ${tables[0]} ${tables[1]} ${sample}

    """
    stub:
    """
    touch merged_tables.csv
    """
}

workflow {
    if (params.help) {
        helpMessage()
        exit 0
    }

    log.info """\
        vmr-pipeline v${workflow.manifest.version}
        ===================================
        Profile     : ${workflow.profile}
        Contigs     : ${params.contigs}
        Species     : ${params.species}
        Sistr       : ${params.sistr_dir ?: params.sistr}
        Ectyper     : ${params.ectyper_dir ?: params.ectyper}
        Kleborate   : ${params.kleborate_dir ?: 'auto'}
        StarAMR     : ${params.staramr_dir ?: 'run'}
        Annotator   : ${params.annotator}
        mobDB       : ${params.mobDB}
        vfDB        : ${params.virulencefinderDB}
        card.json   : ${params.card_json}
        outDir      : ${params.outDir}

        PlasmidsOnly? ${params.plasmids_only}
        """.stripIndent(true)

    def ECTYPER_RESULTS = Channel.empty()
    def SISTR_RESULTS = Channel.empty()
    def KLEBORATE_RESULTS = Channel.empty()
    def VFINDER_RESULTS = Channel.empty()
    //def staticKleborate = params.kleborate    
    // Get the Contigs into a channel
    CONTIGS = Channel
                .fromPath(params.contigs)
                .map { file -> tuple(file.baseName.replaceAll(/\.final\.filtered\.assembly$/, ''), file) }
    // Check the databases before starting, so a missing or stub database fails
    // here with a clear message instead of deep inside a tool
    if (!workflow.stubRun) {
        def problems = []
        def card = file(params.card_json)
        def card_ok = card.exists() && card.size() > 0 && card.withReader { r -> r.read() } == ('{' as char)
        if (!card_ok) {
            problems << "  - CARD: '${params.card_json}' is missing or not JSON (a stub contains 'Data!'; re-download with --download_card_json true)"
        }
        if (params.annotator == 'prokka') {
            problems << checkDbFile("${params.prokkaDB}/PGAP_NCBI.hmm", 'Prokka HMMs', 'download_prokkaDB')
        }
        problems << checkDbFile("${params.icebergDB}/diamond.dmnd", 'ICEberg', 'download_iceberg')
        problems << checkDbFile("${params.icebergDB}/sequences", 'ICEberg', 'download_iceberg')
        problems << checkDbFile("${params.phasterDB}/diamond.dmnd", 'PHASTER', 'download_phaster')
        problems << checkDbFile("${params.bacmet2DB}/bacmet2_confirmed/sequences", 'BacMet2', 'download_bacmet2')
        problems << checkDbFile("${params.bacmet2DB}/bacmet2_predicted/sequences", 'BacMet2', 'download_bacmet2')
        if (!files("${params.virulencefinderDB}/*.fsa").any { f -> f.size() > 0 }) {
            problems << "  - VirulenceFinder: no non-empty .fsa files in '${params.virulencefinderDB}' (re-download with --download_vfDB true)"
        }
        problems = problems.findAll { pr -> pr != null }
        if (problems) {
            error "Some databases are missing or are stubs:\n" + problems.join('\n') +
                  "\nRe-download them with: nextflow run download_databases.nf -profile singularity --overwrite true <flags above>" +
                  " (add --ca_bundle /etc/pki/tls/certs/ca-bundle.crt behind an HTTPS-intercepting firewall)"
        }
    }

    // Genome annotation (Prokka or Bakta); both emit gff, gbk, genome,
    // proteins and genes so downstream steps don't care which one ran
    if (params.annotator == 'bakta') {
        def bakta_version = file(params.baktaDB).resolve('version.json')
        if (!bakta_version.exists()) {
            error "Bakta database not found at '${params.baktaDB}' (no version.json). " +
                  "Download it with: nextflow run download_databases.nf --download_bakta true"
        }
        // A stub DB (from download_databases.nf run with -profile test) has no 'date'
        // and only fails later inside bakta, so catch it here. Skipped in stub runs.
        def bakta_info = new groovy.json.JsonSlurper().parse(bakta_version.toFile())
        if (!workflow.stubRun && (bakta_info.stub || !bakta_info.date)) {
            error "Bakta database at '${params.baktaDB}' is a stub or incomplete " +
                  "(version.json has no 'date'). Re-download it without the test profile: " +
                  "nextflow run download_databases.nf -profile singularity --download_bakta true --overwrite true"
        }
        ANNOTATION_RESULTS = run_bakta(CONTIGS, file(params.baktaDB))
    } else if (params.annotator == 'prokka') {
        ANNOTATION_RESULTS = run_prokka(CONTIGS)
    } else {
        error "Unknown --annotator '${params.annotator}'. Use 'prokka' or 'bakta'."
    }
    MASHER_RESULTS = run_refseq_masher (ANNOTATION_RESULTS.genome)
    
    //check_kleborate_species(MASHER_RESULTS.results)
    //    .set { kleborate_flag_ch }

    //kleborate_flag_ch.view { println "kleborate_flag_ch: $it" }
    //KLEBORATE_RUN = SPECIE.kleborate_flag_ch.filter { it == 'kpsc' || it == 'kosc' }
    // Run kleborate only if the flag says so
    if (params.kleborate_dir) {

        log.info "Using external Kleborate results from: ${params.kleborate_dir}"

        KLEBORATE_RESULTS = Channel
            .fromPath("${params.kleborate_dir}/*.${params.kleborate_suffix}")
            .filter { it.exists() }
            .map { file ->
                def sample = file.name.replace(".${params.kleborate_suffix}", '')
                tuple(sample, file)
            }

    } else {

        run_kleborate_flag = MASHER_RESULTS.flag
        .map { sample, flag_file ->
            def flag = flag_file.text.trim()
            (flag == 'kpsc' || flag == 'kosc') ? tuple(sample, flag) : null
        }
        .filter { it != null }
        kleborate_input = ANNOTATION_RESULTS.genome
        .join(run_kleborate_flag)
        kleborate_input.view()
        KLEBORATE_RESULTS = run_kleborate(kleborate_input)

    } // end kleborate_dir else
    if (params.ectyper_dir) {

        log.info "Using external ECTyper results from: ${params.ectyper_dir}"

        ECTYPER_RESULTS = Channel
            .fromPath("${params.ectyper_dir}/*/*${params.ectyper_suffix}")
            .filter { it.exists() }
            .map { file ->
                def sample = file.parent.name
                tuple(sample, file)
            }

    } else {

        run_ectyper_flag = MASHER_RESULTS.flag
        .map { sample, flag_file ->
            def flag = flag_file.text.trim()
            (flag == 'virulence_ecoli') ? tuple(sample, flag) : null
        }
        .filter { it != null }
        ectyper_input = ANNOTATION_RESULTS.genome
        .join(run_ectyper_flag)
        ECTYPER_RESULTS = run_ectyper(ectyper_input)

        if (params.ectyper == true) {
            ECTYPER_RESULTS = run_ectyper(ANNOTATION_RESULTS.genome)
        }

    } // end ectyper_dir else

    if (params.sistr_dir) {

        log.info "Using external SISTR results from: ${params.sistr_dir}"

        SISTR_RESULTS = Channel
            .fromPath("${params.sistr_dir}/*.${params.sistr_suffix}")
            .filter { it.exists() }
            .map { file ->
                def sample = file.name.replace(".${params.sistr_suffix}", '')
                tuple(sample, file)
            }

    } else {

        run_salmonella_flag = MASHER_RESULTS.flag
        .map { sample, flag_file ->
            def flag = flag_file.text.trim()
            (flag == 'Salmonella enterica' || flag == 'Salmonella bongori') ? tuple(sample, flag) : null
        }
        .filter { it != null }
        salmonella_input = ANNOTATION_RESULTS.genome
        .join(run_salmonella_flag)
        SISTR_RESULTS = run_sistr(salmonella_input)

    } // end sistr_dir else
    run_vfinder_flag = MASHER_RESULTS.flag
    .map { sample, flag_file ->
        def flag = flag_file.text.trim()
        (flag == 'virulence_ecoli' || flag == 'virulence_ent') ? tuple(sample, flag) : null
    }
    .filter { it != null }
    vfinder_input = ANNOTATION_RESULTS.genome
    .join(run_vfinder_flag)
    vfinder_input.view()
    VFINDER_RESULTS = run_virulencefinder(vfinder_input)
       
    if (params.test) {
    log.info "Test mode enabled. Exiting pipeline early for CI testing."
    System.exit(0)
    }    
    //if (params.sistr == true) {
    //   SISTR_RESULTS = run_sistr(ANNOTATION_RESULTS.genome) 
    //}
    //if (params.kleborate == 'kpsc' || params.kleborate == 'kosc'){
    //   KLEBORATE_RESULTS = run_kleborate(ANNOTATION_RESULTS.genome)
    //}
    if (params.vfinder){
       VFINDER_RESULTS = run_virulencefinder(ANNOTATION_RESULTS.genome)
    }
    //Run Iceberg
    ICEBERG_RESULTS = run_iceberg(ANNOTATION_RESULTS.proteins.join(ANNOTATION_RESULTS.genome))
    // Run Phaster (prophage/phage protein BLAST)
    PHASTER_RESULTS = run_phaster(ANNOTATION_RESULTS.proteins)
    INTEGRON_FINDER_RESULTS =run_integron_finder(ANNOTATION_RESULTS.genome)
    ISLAND_PATH_RESULTS = run_island_path(ANNOTATION_RESULTS.gbk)
    DIGIS_RESULTS = run_digis(ANNOTATION_RESULTS.genome.join(ANNOTATION_RESULTS.gbk))
   // Run mob_recon on the contigs.
    MOB_EXTERNAL = Channel.empty()
    if (params.mob_recon_dir) {

        log.info "Using external MOB-suite results from: ${params.mob_recon_dir}"

         MOB_CONTIG_TABLE = Channel
            .fromPath("${params.mob_recon_dir}/*/*${params.mob_suffix}")
            .filter { it.exists() }
            .map { file ->
                 def sample = file.parent.name
                 tuple(sample, file)
            }

    } else {

        log.info "Running MOB-suite (mob_recon)"

        MOB_RESULTS = run_mobSuite(ANNOTATION_RESULTS.genome)

        MOB_CONTIG_TABLE = MOB_RESULTS.contig_table
    }
//    if (params.mob_recon_dir) {

//        MOB_EXTERNAL = Channel
//           .fromPath("${params.mob_recon_dir}/*/*${params.mob_suffix}")
//           .map { file ->
//               def sample = file.parent.name
//            tuple(sample, file)
//           }

//    }
//    if (params.mob_recon_dir) {
//    log.info "Using external MOB-suite results from: ${params.mob_recon_dir}"

//    MOB_RESULTS = Channel
//       .fromPath("${params.mob_recon_dir}/*/*${params.mob_suffix}")
//      .map { file ->
//           def sample = file.parent.name
           // wrap in a map with key 'contig_table'
//           tuple(sample, [contig_table: file])
//       }
//    } else {
//    log.info "Running MOB-suite (mob_recon)"
//    MOB_RESULTS = run_mobSuite(ANNOTATION_RESULTS.genome)
//    }

    //MOB_RESULTS = run_mobSuite(ANNOTATION_RESULTS.genome)
    // Run star_amr
    if (params.staramr_dir) {

        log.info "Using external StarAMR results from: ${params.staramr_dir}"

        STARAMR_RESULTS = Channel
            .fromPath("${params.staramr_dir}/*/*${params.staramr_suffix}")
            .filter { it.exists() }
            .map { file ->
                def sample = file.parent.name
                tuple(sample, file)
            }

    } else {
        STARAMR_RESULTS = runStarAMR(ANNOTATION_RESULTS.genome)
    }
    // Run Abricate
    ABRICATE_RESULTS=run_abricate(ANNOTATION_RESULTS.genome)	    
    // Get the CARD Json
    JSON = Channel.fromPath(params.card_json)
    // Load RGI database locally.
    LOCAL_DB = load_RGI_database(JSON)

    // Run RGI
    // Does the user want to run RGI on plasmids only?
    if ( params.plasmids_only ){
        // Merge plasmid seqs into a single file
        PLASMID_CONTIGS = concatenate_plasmid_seqs(MOB_RESULTS.plasmid_fastas)
        // Run RGI on the plasmid contigs only
        RGI_RESULTS = run_RGI(  PLASMID_CONTIGS.contigs,
                                LOCAL_DB.out.collect()  )
    } else { 
        // Otherwise, just run RGI on the full sample set
        RGI_RESULTS = run_RGI(ANNOTATION_RESULTS.genome, LOCAL_DB.out.collect())
    }

    // Create channel with tables to be combined
   // TABLES = RGI_RESULTS.table 
   //             .concat(MOB_RESULTS.contig_table)
   //             .groupTuple(size: 2)
    
   // Map MOB_RESULTS to get contig_table channel for the merge
//    MOB_CONTIG_TABLE = MOB_RESULTS.contig_table
//      MOB_CONTIG_TABLE = Channel
//       .fromPath("${params.mob_recon_dir}/*/*${params.mob_suffix}")
//        .map { file ->
  //      println "FOUND MOB FILE: $file"
//        def sample = file.parent.name
//        tuple(sample, file)
//    }
//    RGI_RESULTS.table.view { "RGI sample -> ${it[0]}" }
//    MOB_CONTIG_TABLE.view { "MOB sample -> ${it[0]}" }
    RGI_RESULTS.table.view { "RGI sample -> ${it[0]}" }
    if (MOB_CONTIG_TABLE != null) {
      MOB_CONTIG_TABLE.view { "MOB sample -> ${it[0]}" }
    } else {
      log.warn "MOB_CONTIG_TABLE is null!"
    }   
    MERGE_INPUT = RGI_RESULTS.table
              .join(MOB_CONTIG_TABLE)
              .map { sample, rgi_file, mob_file -> 
                  tuple(sample, [rgi_file, mob_file])
              }
    MERGE_INPUT.view { sample, files ->
    println "Merging sample: $sample"
    println "  RGI file: ${files[0]}"
    println "  MOB file: ${files[1]}"
    }
    MERGED = merge_tables(MERGE_INPUT)
    // Merge the tables using an included script
    //MERGE_TAB = merge_tables(TABLES)
    CAT_TAB = MERGED
           .flatten()              // make it a single stream
           .collectFile(           // combine all CSVs
               name: 'Mob_rgi_contig_results.csv',
               keepHeader: true,
               skip: 1,
               storeDir: params.outDir
           )
} 


