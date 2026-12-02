// Joint salmon quant of each sample's PathWeaver contigs with the Pf transcripts, so contig counts
// share units with the transcript quants. Contigs are labelled with var/rifin/... domains (nhmmscan)
// and with the 3D7 gene they match (minimap2 against that gene's transcripts).

// References shared by every sample: the Pf transcripts (pf_transcripts, else the host2 sequences
// not listed in the host2 contigs file), the Pf genome as decoys, the transcripts of the gene-set
// genes, and the pressed domain HMMs.
process RNASEQ_JOINT_QUANT_REFS {

    tag "joint_quant_refs"
    label 'process_single'

    input:
    tuple path(host2_fasta),
          path(host2_contigs),
          path(pf_transcripts, stageAs: 'pf_transcripts_in/*'),
          path(pf_genome, stageAs: 'pf_genome_in/*'),
          path(gene_sets),
          path(hmms, stageAs: 'hmm_in?/*'),
          val(hmm_sets)

    output:
    tuple path("gentrome_base.fa.gz"), path("decoys.txt"), path("tx2gene.tsv"), path("vsa_transcripts.fa"), path("gene_sets.tsv"), path("hmm_db")

    script:
    def tx_in = pf_transcripts ? "${pf_transcripts}" : ''
    def hmm_list = hmms instanceof List ? hmms : [hmms]
    def hmm_pairs = [hmm_sets, hmm_list].transpose().collect { s, f -> "${s}:${f}" }.join(' ')
    """
    # Pf transcripts with their full headers
    if [ -n "${tx_in}" ]; then
        zcat -f ${tx_in} > pf_transcripts_full.fa
    else
        awk 'NR==FNR{if(\$1 != "") drop[\$1]=1; next} /^>/{keep=!(substr(\$1, 2) in drop)} keep' \\
            <(zcat -f ${host2_contigs}) <(zcat -f ${host2_fasta}) > pf_transcripts_full.fa
    fi
    if ! grep -q '^>' pf_transcripts_full.fa; then
        echo "no Pf transcripts: ${host2_fasta} has no sequences beyond those listed in ${host2_contigs}; set --rnaseq_pf_transcripts_fnp" >&2
        exit 1
    fi
    # transcript -> gene from Ensembl-style "gene:" fields, else the name without its .N suffix
    awk '/^>/{n=substr(\$1, 2); g=n; if(match(\$0, / gene:[^ ]+/)) g=substr(\$0, RSTART+6, RLENGTH-6); else sub(/\\.[0-9]+\$/, "", g); print n "\\t" g}' \\
        pf_transcripts_full.fa > tx2gene.tsv
    awk '/^>/{print \$1; next} {print}' pf_transcripts_full.fa > pf_transcripts.fa

    zcat -f ${pf_genome} | awk '/^>/{print \$1; next} {print}' > pf_genome.fa
    grep '^>' pf_genome.fa | cut -c2- > decoys.txt
    if awk 'NR==FNR{d[\$1]=1; next} (\$1 in d){found=1} END{exit !found}' decoys.txt tx2gene.tsv; then
        echo "a Pf transcript has the same name as a sequence of ${pf_genome}" >&2
        exit 1
    fi
    cat pf_transcripts.fa pf_genome.fa | gzip > gentrome_base.fa.gz

    cp ${gene_sets} gene_sets.tsv
    awk -F'\\t' 'NR==FNR{if(FNR > 1) want[\$1]=1; next} (\$2 in want){print \$1}' gene_sets.tsv tx2gene.tsv > vsa_transcripts.txt
    if [ ! -s vsa_transcripts.txt ]; then
        echo "none of the genes in ${gene_sets} have a Pf transcript" >&2
        exit 1
    fi
    awk 'NR==FNR{want[\$1]=1; next} /^>/{keep=(substr(\$1, 2) in want)} keep' vsa_transcripts.txt pf_transcripts.fa > vsa_transcripts.fa
    awk -F'\\t' 'NR==FNR{have[\$2]=1; next} FNR > 1 && !(\$1 in have){n++} END{if(n) print n " gene-set genes have no Pf transcript" > "/dev/stderr"}' \\
        tx2gene.tsv gene_sets.tsv

    mkdir -p hmm_db
    for pair in ${hmm_pairs}; do
        set_name=\${pair%%:*}
        zcat -f \${pair#*:} > hmm_db/\${set_name}.hmm
        hmmpress hmm_db/\${set_name}.hmm > /dev/null
    done
    rm -f pf_transcripts_full.fa pf_transcripts.fa pf_genome.fa vsa_transcripts.txt
    """

    stub:
    """
    echo | gzip > gentrome_base.fa.gz
    touch decoys.txt tx2gene.tsv vsa_transcripts.fa
    cp ${gene_sets} gene_sets.tsv
    mkdir -p hmm_db
    """
}


process RNASEQ_JOINT_QUANT {

    tag "${sample_id}_joint_quant"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true

    input:
    // contigs: <set>_output_aboveCutOff.fasta per PathWeaver set
    tuple val(sample_id),
          path(contigs, stageAs: 'contigs/*'),
          path(r1),
          path(r2),
          path(filtered_quant, stageAs: 'filtered_quant/*'),
          path(kmer_sort_counts, stageAs: 'kmer_sort/*'),
          path(gentrome_base),
          path(decoys),
          path(tx2gene),
          path(vsa_transcripts),
          path(gene_sets),
          path(hmm_db),
          val(pub_dir)

    output:
    tuple val(sample_id),
          path("${sample_id}_joint_quant.sf.gz"),
          path("${sample_id}_joint_quant_lib_format_counts.json"),
          path("${sample_id}_joint_quant_meta_info.json"),
          path("${sample_id}_set_counts.tsv"),
          path("${sample_id}_pathweaver_group_counts.tsv"),
          path("${sample_id}_contig_counts.tsv"),
          path("${sample_id}_vsa_gene_counts.tsv"),
          path("${sample_id}_domain_counts.tsv")

    script:
    def sets = (contigs instanceof List ? contigs : [contigs]).collect { f -> "${f}".tokenize('/')[-1] - ~/_output_aboveCutOff\.fasta$/ }.sort()
    def ats_regroup = params.rnaseq_joint_quant_ats_regroup.toString().toBoolean()
    def ats_args = ats_regroup || params.rnaseq_joint_quant_ats_bucket.toString().toBoolean()
        ? "--ats_bucket --ats_min_fraction ${params.rnaseq_joint_quant_ats_min_fraction}" + (ats_regroup ? ' --ats_regroup --contigs contigs.fa' : '')
        : ''
    """
    # contigs renamed <set>__<contig>; the PathWeaver header (group, coverage) goes in a key
    : > contigs.fa
    printf 'name\\tset\\tlength\\tpw_header\\n' > contig_key.tsv
    for set_name in ${sets.join(' ')}; do
        awk -v set=\$set_name -v key=contig_key.tsv '
            function flush() { if (n != "") print n "\\t" set "\\t" len "\\t" h >> key }
            /^>/{flush(); h=substr(\$0, 2); split(h, a, "["); n=set "__" a[1]; len=0; print ">" n; next}
            {len += length(\$0); print}
            END{flush()}' contigs/\${set_name}_output_aboveCutOff.fasta >> contigs.fa
    done

    cat contigs.fa <(zcat ${gentrome_base}) > gentrome.fa
    salmon index -t gentrome.fa -d ${decoys} -i salmon_idx -p ${task.cpus}
    salmon quant \\
        -i salmon_idx \\
        -l A \\
        -1 ${r1} -2 ${r2} \\
        -p ${task.cpus} \\
        --gcBias \\
        -o joint_quant
    rm -rf salmon_idx gentrome.fa

    # domains on each set's contigs that has an HMM
    hits=()
    for set_name in ${sets.join(' ')}; do
        [ -f ${hmm_db}/\${set_name}.hmm ] || continue
        awk -v p="\${set_name}__" '/^>/{keep=(index(substr(\$1, 2), p) == 1)} keep' contigs.fa > \${set_name}_contigs.fa
        [ -s \${set_name}_contigs.fa ] || continue
        nhmmscan --nonull2 --incT 50 --incdomT 50 -T 50 --notextw --cpu ${task.cpus} \\
            --tblout \${set_name}_hmm_hits.txt -o /dev/null ${hmm_db}/\${set_name}.hmm \${set_name}_contigs.fa
        hits+=(\${set_name}_hmm_hits.txt)
    done

    # 3D7 gene of each contig
    if [ -s contigs.fa ] && [ -s ${vsa_transcripts} ]; then
        minimap2 -c -x asm20 -s 30 -N 10 -t ${task.cpus} ${vsa_transcripts} contigs.fa > contigs_vs_3d7.paf
    else
        : > contigs_vs_3d7.paf
    fi

    rnaseq_joint_quant_summary.py \\
        --sample ${sample_id} \\
        --sets ${sets.join(',')} \\
        --contig_key contig_key.tsv \\
        --quant joint_quant/quant.sf \\
        --filtered_quant ${filtered_quant} \\
        --kmer_sort_counts ${kmer_sort_counts} \\
        --tx2gene ${tx2gene} \\
        --gene_sets ${gene_sets} \\
        --hmm_hits "\${hits[@]}" \\
        --paf contigs_vs_3d7.paf \\
        ${ats_args} \\
        --out_prefix ${sample_id}

    elucidator addColumn \\
        --file joint_quant/quant.sf \\
        --delim tab --header \\
        --newColumnName sample --element ${sample_id} \\
        --overWrite --out ${sample_id}_joint_quant.sf.gz
    ln -s joint_quant/lib_format_counts.json ${sample_id}_joint_quant_lib_format_counts.json
    ln -s joint_quant/aux_info/meta_info.json ${sample_id}_joint_quant_meta_info.json
    """

    stub:
    def sets = (contigs instanceof List ? contigs : [contigs]).collect { f -> "${f}".tokenize('/')[-1] - ~/_output_aboveCutOff\.fasta$/ }.sort()
    """
    echo | gzip > ${sample_id}_joint_quant.sf.gz
    touch ${sample_id}_joint_quant_lib_format_counts.json ${sample_id}_joint_quant_meta_info.json
    for t in set_counts pathweaver_group_counts contig_counts vsa_gene_counts domain_counts; do
        printf 'sample\\tsets\\n${sample_id}\\t${sets.join(',')}\\n' > ${sample_id}_\${t}.tsv
    done
    """
}
