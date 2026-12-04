#!/usr/bin/env nextflow
// Replication of Feigin et al. 2017 Nat Genet 49:825 (GECCO, schatzlab/GECCO e2730d1)
// on the PDAC v2 WGS cohort. FunSeq2 2.1.0 (gersteinlab/FunSeq2 dc0c857) + GECCO scripts,
// run twice: "asis" (original code and conventions) and "fixed" (documented patches).
nextflow.enable.dsl = 2

process FETCH_CODE {
    container params.tools_container
    cpus 1; memory '2 GB'; time '1h'
    errorStrategy 'retry'; maxRetries 3
    storeDir "${params.store}/code/funseq2_${params.funseq_sha}_gecco_${params.gecco_sha}"
    output:
    path 'funseq2.1.0.tar.gz', emit: funseq
    path 'gecco_src', emit: gecco
    script:
    """
    wget -q -O fs.tgz https://codeload.github.com/gersteinlab/FunSeq2/tar.gz/${params.funseq_sha}
    tar xzf fs.tgz --wildcards --strip-components=1 '*/funseq2.1.0.tar.gz'
    wget -q -O g.tgz https://codeload.github.com/schatzlab/GECCO/tar.gz/${params.gecco_sha}
    mkdir gx && tar xzf g.tgz -C gx --strip-components=1 && mv gx/src gecco_src
    test -s funseq2.1.0.tar.gz && test -s gecco_src/genes_ensembl && test -s gecco_src/calculate_pvalues.sh
    rm -rf fs.tgz g.tgz gx
    """
}

process BUILD_TFM {
    container params.funseq_container
    cpus 1; memory '2 GB'; time '1h'
    errorStrategy 'retry'; maxRetries 2
    storeDir "${params.store}/code/tfmpvalue_${params.tfm_sha}"
    output:
    path 'TFMpvalue-sc2pv', emit: bin
    path 'tfm_check.txt'
    script:
    """
    set -o pipefail
    wget -q -O t.tgz https://codeload.github.com/blinard-BIOINFO/libtfmpvalue/tar.gz/${params.tfm_sha}
    mkdir t && tar xzf t.tgz -C t --strip-components=1
    cxx=\$(command -v g++ || command -v x86_64-conda-linux-gnu-g++)
    # Makefile target TFMpvalue-sc2pv: g++ -O3 -DJASPAR=1 -DPROGRAM=1 <sources>
    (cd t && \$cxx -O3 -DJASPAR=1 -DPROGRAM=1 src/TFMpvalue.cpp src/Matrix.cpp src/ArgumentException.cpp \
        src/FileException.cpp src/ParseException.cpp -Iinclude -o ../TFMpvalue-sc2pv)
    # check on a log-odds matrix written the way FunSeq2 writes pwm/<motif> (rows A C G T, tab separated)
    printf '1.2\t-1.5\t-1.5\t-1.5\n-1.5\t1.2\t-1.5\t-1.5\n-1.5\t-1.5\t1.2\t-1.5\n-1.5\t-1.5\t-1.5\t1.2\n' > m.txt
    out=\$(./TFMpvalue-sc2pv -a 0.25 -c 0.25 -g 0.25 -t 0.25 -s 4.7 -m m.txt -w)
    echo "\$out" > tfm_check.txt
    # only ACGT (score 4.8) reaches 4.7; next best word scores 2.1: P = 1/256
    echo "\$out" | awk '{ d = \$3 - 1/256; if (d < 0) d = -d; print "P", \$3; exit (d > 1e-6) }'
    rm -rf t t.tgz m.txt
    """
}

process FUNSEQ_DATA {
    container params.tools_container
    cpus 2; memory '4 GB'; time '12h'
    errorStrategy 'retry'; maxRetries 2
    storeDir "${params.store}/funseq2.1.0_data"
    output:
    path 'FunSeq2.1.0_data', emit: full
    path 'data_lite', emit: lite
    script:
    """
    set -o pipefail
    wget -q -O - ${params.funseq_data_url} | tar xf -
    d=FunSeq2.1.0_data
    for f in 1kg.phase1.snp.bed.gz 1kg.phase1.snp.bed.gz.tbi All_hg19_RS.bw ENCODE.annotation.gz ENCODE.tf.bound.union.bed \\
             drm.gene.bed mrm.gene.bed hot.regions.bed sensitive.bed conserved.bed human_g1k_v37.fasta human_ancestor_GRCh37_e59.fa \\
             motif.PFM motif.score.cut weighted.score.txt gene.strong.selection gencode/gencode.v16.cds.bed gencode/gencode.v16.promoter.bed; do
      test -s \$d/\$f || { echo "missing \$f"; exit 1; }
    done
    python3 -c "import os,sys; t=sum(os.path.getsize(os.path.join(r,f)) for r,_,fs in os.walk('\$d') for f in fs); print(t); sys.exit(t < 14000000000)"
    mkdir data_lite
    cp -r \$d/cancer_recurrence \$d/weighted.score.txt \$d/ENCODE.annotation.gz data_lite/
    """
}

process PREP_HG19 {
    container params.adwgs_container
    cpus 4; memory '48 GB'; time '4h'
    publishDir "${params.outdir}/mutations", mode: 'copy'
    input:
    path maf
    path chain
    output:
    path 'snv_hg19.tsv', emit: snv
    path 'donor_filter.tsv', emit: filter
    path 'prep_summary.tsv'
    script:
    """
    export R_LIBS=/opt/adwgs/Rlib OMP_NUM_THREADS=1
    prep_hg19.R ${maf} ${chain}
    """
}

process DONOR_BEDS {
    container params.tools_container
    cpus 2; memory '24 GB'; time '2h'
    publishDir "${params.outdir}/mutations", mode: 'copy', pattern: '*.tsv'
    input:
    path snv
    path fasta
    path fai
    path filt
    path rna
    output:
    path 'beds_asis/*.bed', emit: asis
    path 'beds_fixed/*.bed', emit: fixed
    path 'donors_used.tsv', emit: donors
    path 'ref_check.tsv'
    script:
    """
    donor_beds.py ${snv} ${fasta} ${fai} ${filt} ${rna} ${params.pilot_n}
    """
}

process EXPR_PREP {
    container params.r_container
    cpus 2; memory '24 GB'; time '2h'
    publishDir "${params.outdir}/expression", mode: 'copy', pattern: '*.tsv'
    input:
    path counts
    path samples
    path gtf
    path donors
    output:
    path 'EXP', emit: exp
    path 'expr_donors.tsv', emit: donors
    path 'expr_summary.tsv'
    script:
    """
    expr_prep.R ${counts} ${samples} ${gtf} ${donors}
    """
}

process FUNSEQ {
    tag "${mode}_${task.index}"
    container params.funseq_container
    cpus params.funseq_cpus; memory "${params.funseq_mem_gb} GB"; time '48h'
    errorStrategy 'retry'; maxRetries 1
    publishDir "${params.outdir}/funseq/${mode}", mode: 'copy', pattern: '*.{log,error.log}'
    input:
    tuple val(mode), path(beds, stageAs: 'beds/*')
    path code
    path data
    path tfm
    output:
    tuple val(mode), path("Output.${mode}.${task.index}.vcf"), emit: vcf
    path '*.log'
    script:
    """
    run_funseq_batch.sh ${code} ${data} beds ${task.cpus} Output.${mode}.${task.index}.vcf ${tfm}
    mv funseq.log funseq.${mode}.${task.index}.log
    """
}

process RECUR {
    tag "${mode}"
    container params.funseq_container
    cpus 2; memory '32 GB'; time '12h'
    publishDir "${params.outdir}/funseq/${mode}", mode: 'copy'
    input:
    tuple val(mode), path(vcfs)
    path code
    path lite
    path keep
    output:
    tuple val(mode), path("Recur.Summary"), emit: recur
    path 'Candidates.Summary'
    path 'recur_counts.tsv'
    script:
    """
    mkdir fs && pigz -dc ${code} | pigz -dc | tar xf - -C fs
    # one header, as in a single FunSeq2 run: Funseq_SNV::recur does not skip '#' lines, so each
    # extra batch header became a fake variant id that "recurred" across batches
    first=1
    for f in ${vcfs}; do
        if [ \$first = 1 ]; then cat \$f; first=0; else grep -v '^#' \$f || true; fi
    done > Output.all.vcf
    # --recur_donors: recurrence over a subset of donors (FunSeq2 annotates each variant on its
    # own, so the per-donor FunSeq2 output is reused unchanged)
    if [ -s ${keep} ]; then
        awk 'NR==FNR { k[\$1] = 1; next } /^#/ { print; next }
             match(\$0, /SAMPLE=[^;]*/) { if (substr(\$0, RSTART + 7, RLENGTH - 7) in k) print }' ${keep} Output.all.vcf > Output.vcf
    else
        mv Output.all.vcf Output.vcf
    fi
    rm -f Output.all.vcf
    funseq_recur.pl fs/funseq2-1.0/Funseq2/lib Output.vcf ${lite} Recur.Summary Candidates.Summary
    printf "donors\\t%s\\nsnv_records\\t%s\\nrecur_lines\\t%s\\ntfp_lines\\t%s\\n" \\
      "\$(grep -o 'SAMPLE=[^;]*' Output.vcf | sort -u | wc -l)" "\$(grep -c 'SAMPLE=' Output.vcf)" \\
      "\$(wc -l < Recur.Summary)" "\$(grep -c '^TFP(' Recur.Summary || true)" > recur_counts.tsv
    rm Output.vcf
    """
}

process GECCO_TFP {
    tag "${mode}"
    container params.funseq_container
    cpus 1; memory '8 GB'; time '6h'
    publishDir "${params.outdir}/gecco/${mode}", mode: 'copy', pattern: '{Recur.Summary.TFP.bed,TFP_mutation_rates,TFP_stats}'
    input:
    tuple val(mode), path(recur)
    path gecco
    path lite
    output:
    tuple val(mode), path('split_files/split_*'), emit: splits
    tuple val(mode), path('Recur.Summary.TFP.bed'), path('TFP_mutation_rates'), emit: tfp
    path 'TFP_stats'
    script:
    """
    gecco_tfp.sh ${gecco} ${recur} ${lite}/ENCODE.annotation.gz ${params.n_splits}
    """
}

process GECCO_PVAL {
    tag "${mode}_${split.name}"
    container params.funseq_container
    cpus 1; memory '4 GB'; time '24h'
    errorStrategy 'retry'; maxRetries 2
    input:
    tuple val(mode), path(split)
    path gecco
    path exp, stageAs: 'EXP'
    output:
    tuple val(mode), path("${split.name}_done"), emit: done
    script:
    def strict = mode == 'fixed' ? ' strict' : ''   // empty for asis keeps its cached tasks
    """
    gecco_pvalues.sh ${gecco} ${split} ${mode} ${params.n_perm}${strict}
    """
}

process GECCO_FDR {
    tag "${mode}"
    container params.r_container
    cpus 1; memory '8 GB'; time '2h'
    publishDir "${params.outdir}/gecco/${mode}", mode: 'copy'
    input:
    tuple val(mode), path(done)
    output:
    tuple val(mode), path("Recur.Summary.TFP.processed.${mode}.tsv"), emit: processed
    path '*.tsv'
    script:
    """
    gecco_fdr.R ${mode} 3 ${done}
    """
}

// ---- added modules (not in GECCO): covariates, corrected model, EMS, pathways ----
process BUILD_COV {
    container params.r_container
    cpus 2; memory '32 GB'; time '4h'
    publishDir "${params.outdir}/corrected", mode: 'copy', pattern: '*.tsv'
    input:
    path cov_dir, stageAs: 'cov'
    path gtf
    path expr_donors
    output:
    tuple path('cov_donors.tsv'), path('gene_cn.tsv.gz'), emit: cov
    path 'cov_summary.tsv'
    script:
    """
    build_covariates.R cov/cov_manifest.tsv cov/purple_cnv_gene cov/purple_purity \\
      cov/pcawg/all_samples.consensus_CN.by_gene.170214.txt.gz cov/pcawg/consensus.20170217.purity.ploidy.txt.gz \\
      ${gtf} ${expr_donors}
    """
}

process GECCO_CORR {
    tag "${mode}_${model}"
    container params.r_container
    cpus params.corr_cpus; memory "${params.corr_mem_gb} GB"; time '48h'
    publishDir "${params.outdir}/corrected/${mode}", mode: 'copy'
    input:
    tuple val(mode), path(processed), val(model)
    path exp, stageAs: 'EXP'
    tuple path(cov), path(gcn)
    path donors
    path gecco
    output:
    path '*.tsv'
    script:
    """
    gecco_corrected.R ${model} ${processed} EXP/exp_seq.cleaned ${cov} ${gcn} ${donors} ${gecco}/genes_ensembl \\
      ${params.n_control} ${task.cpus} 3
    """
}

process GECCO_EMS {
    tag "${mode}"
    container params.r_container
    cpus 2; memory '48 GB'; time '6h'
    publishDir "${params.outdir}/ems", mode: 'copy'
    input:
    tuple val(mode), path(bed), path(rates)
    path exp, stageAs: 'EXP'
    path expr_donors
    path gtf
    path lite
    path gecco
    output:
    path '*.tsv'
    script:
    """
    gecco_ems.R ${mode} EXP/exp_seq.cleaned ${expr_donors} ${gtf} ${lite}/ENCODE.annotation.gz ${gecco}/genes_ensembl ${rates}
    """
}

process GECCO_PATHWAY {
    tag "${mode}"
    container params.r_container
    cpus 1; memory '24 GB'; time '6h'
    publishDir "${params.outdir}/pathway", mode: 'copy'
    input:
    tuple val(mode), path(bed), path(rates)
    path gecco
    path lite
    output:
    path '*.tsv'
    script:
    """
    gecco_pathway.R ${mode} ${bed} ${gecco}/genes_ensembl ${lite}/ENCODE.annotation.gz ${params.pathway_min_donors}
    """
}

workflow {
    ['maf', 'resources', 'store', 'outdir', 'adwgs_container', 'r_container', 'expr_counts', 'expr_samples', 'rna_patients', 'hg19_fasta']
        .each { if (!params[it]) error "--${it} is required" }
    def modes = params.modes.tokenize(',')

    code = FETCH_CODE()
    fsdata = FUNSEQ_DATA()
    tfm = BUILD_TFM()
    prep = PREP_HG19(file(params.maf), file("${params.resources}/hg38ToHg19.over.chain.gz"))
    beds = DONOR_BEDS(prep.snv, file(params.hg19_fasta), file("${params.hg19_fasta}.fai"), prep.filter, file(params.rna_patients))
    // --exp_dir: a prepared expression folder (EXP/exp_seq.cleaned + expr_donors.tsv), e.g. the
    // ICGC FPKM the paper used; otherwise built from raw counts
    def expr
    if (params.exp_dir) {
        expr = [exp: Channel.value(file("${params.exp_dir}/EXP", type: 'dir')),
                donors: Channel.value(file("${params.exp_dir}/expr_donors.tsv"))]
    } else {
        expr = EXPR_PREP(file(params.expr_counts), file(params.expr_samples), file("${params.resources}/gencode.v41.annotation.gtf.gz"), beds.donors)
    }

    // batches in file-name order, so that FunSeq2 tasks resume from cache
    def sorted = { ch -> ch.flatten().toSortedList { a, b -> a.name <=> b.name }.flatMap { it }.collate(params.funseq_batch) }
    batches = sorted(beds.asis).map { ['asis', it] }
        .mix(sorted(beds.fixed).map { ['fixed', it] })
        .filter { modes.contains(it[0]) }
    fs = FUNSEQ(batches, code.funseq, fsdata.full, tfm.bin)
    keep = file(params.recur_donors ?: "${projectDir}/assets/NO_FILE")
    rc = RECUR(fs.vcf.groupTuple(), code.funseq, fsdata.lite, keep)
    tfp = GECCO_TFP(rc.recur, code.gecco, fsdata.lite)
    pv = GECCO_PVAL(tfp.splits.flatMap { m, sp -> (sp instanceof List ? sp : [sp]).collect { f -> [m, f] } }, code.gecco, expr.exp)
    fdr = GECCO_FDR(pv.done.groupTuple())

    gtf = file("${params.resources}/gencode.v41.annotation.gtf.gz")
    GECCO_EMS(tfp.tfp, expr.exp, expr.donors, gtf, fsdata.lite, code.gecco)
    GECCO_PATHWAY(tfp.tfp, code.gecco, fsdata.lite)
    if (params.cov_dir) {
        cov = BUILD_COV(file(params.cov_dir), gtf, expr.donors)
        corr_in = fdr.processed.filter { params.corr_modes.tokenize(',').contains(it[0]) }
            .combine(Channel.fromList(params.corr_models.tokenize(',')))
        GECCO_CORR(corr_in, expr.exp, cov.cov, beds.donors, code.gecco)
    }
}
