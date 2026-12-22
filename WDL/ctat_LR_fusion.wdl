version 1.0


workflow ctat_LR_fusion_wf {

    input {
       String sample_name
       File? transcripts
       File? LR_bam
       File genome_lib_tar_mm2_only
       File genome_lib_tar_with_STAR_idx
       Float? min_FFPM
       Int? min_num_LR
       Int? min_LR_novel_junction_support
       Int? min_per_id
       Int? min_J
       Int? min_sumJS
       Int? min_novel_junction_support
       Int? num_total_reads
       Int? max_intron_length
       Int min_trans_overlap_length = 25
       File? illumina_left_fq
       File? illumina_right_fq
       String? FI_extra_params
       String? cb_tag
       String? umi_tag
       Int? max_promiscuity
       Int? min_pct_dom_promiscuity
       Boolean vis = false

       String docker="trinityctat/ctat_lr_fusion:latest"
       Int cpu = 10
       String memory="50G"
       Int preemptible = 0
       Int maxRetries = 0
       Float disk_space_multiplier = 3.0
      
     }
    
     call CTAT_LR_FUSION_TASK {
        input:
          sample_name=sample_name,
          transcripts=transcripts,
          LR_bam=LR_bam,
          genome_lib_tar= if defined(illumina_left_fq) then genome_lib_tar_with_STAR_idx else genome_lib_tar_mm2_only,
          min_FFPM = min_FFPM,
          min_num_LR = min_num_LR,
          min_LR_novel_junction_support=min_LR_novel_junction_support,
          min_per_id=min_per_id,
          min_J=min_J,
          min_sumJS=min_sumJS,
          min_novel_junction_support=min_novel_junction_support,
          num_total_reads=num_total_reads,
          max_intron_length=max_intron_length,
          min_trans_overlap_length=min_trans_overlap_length,
          illumina_left_fq=illumina_left_fq,
	      illumina_right_fq=illumina_right_fq,
          FI_extra_params=FI_extra_params,
          cb_tag=cb_tag,
          umi_tag=umi_tag,
          max_promiscuity=max_promiscuity,
          min_pct_dom_promiscuity=min_pct_dom_promiscuity,
          vis=vis,
         
          docker=docker,
          cpu=cpu,
          memory=memory,
          preemptible=preemptible,
          maxRetries=maxRetries,
          disk_space_multiplier=disk_space_multiplier
     }

     output {
         File fusion_report = CTAT_LR_FUSION_TASK.fusion_report
         File fusion_report_abridged = CTAT_LR_FUSION_TASK.fusion_report_abridged
         File prelim_fusion_report = CTAT_LR_FUSION_TASK.prelim_fusion_report
         File prelim_fusion_report_abridged = CTAT_LR_FUSION_TASK.prelim_fusion_report_abridged
         File? fusion_report_html = CTAT_LR_FUSION_TASK.fusion_report_html
         File igv_tar = CTAT_LR_FUSION_TASK.igv_tar
         File? sc_fusion_summary = CTAT_LR_FUSION_TASK.sc_fusion_summary
         File? sc_cell_fusion_counts = CTAT_LR_FUSION_TASK.sc_cell_fusion_counts
         File? sc_read_umi_assignments = CTAT_LR_FUSION_TASK.sc_read_umi_assignments
     }
}


task CTAT_LR_FUSION_TASK {

    input {
       String sample_name
       File? transcripts
       File? LR_bam
       File genome_lib_tar
       Int? min_per_id
       Float? min_FFPM
       Int? min_num_LR
       Int? min_LR_novel_junction_support
       Int? min_J
       Int? min_sumJS
       Int? min_novel_junction_support
       Int? num_total_reads
       Int? max_intron_length
       Int? min_trans_overlap_length
       File? illumina_left_fq
       File? illumina_right_fq
       String? FI_extra_params
       String? cb_tag
       String? umi_tag
       Int? max_promiscuity
       Int? min_pct_dom_promiscuity
       Boolean vis = false
       Boolean no_ctat_mm2 = false 
        
       String docker
       Int cpu
       String memory
       Int preemptible
       Int maxRetries
       Float disk_space_multiplier
  }

  Int disk_space = ceil( (size(genome_lib_tar, "GB") + 10*size(transcripts, "GB") + 2*size(illumina_left_fq, "GB") + 10*size(LR_bam, "GB") ) * disk_space_multiplier)

  String no_ctat_mm2_flag = if (no_ctat_mm2) then "--no_ctat_mm2" else ""
  String vis_flag = if (vis) then "--vis" else ""
  
  command <<<

    set -ex

    # untar the genome lib
    tar xvf ~{genome_lib_tar}
    rm ~{genome_lib_tar}
    
    # ctat-LR-fusion

    ctat-LR-fusion --version

    ctat-LR-fusion \
                ~{"-T " + transcripts } \
                ~{"--LR_bam " + LR_bam } \
                --genome_lib_dir ctat_genome_lib_build_dir \
                ~{"--min_num_LR " + min_num_LR } \
                ~{"--min_LR_novel_junction_support " + min_LR_novel_junction_support } \
                ~{"--min_J " + min_J } \
                ~{"--min_sumJS " + min_sumJS } \
                ~{"--min_novel_junction_support " + min_novel_junction_support } \
                ~{"--min_FFPM " + min_FFPM } \
                ~{"--min_per_id " + min_per_id } \
                ~{"--num_total_reads " + num_total_reads } \
                ~{"--max_intron_length " + max_intron_length } \
                ~{"--min_trans_overlap_length " + min_trans_overlap_length } \
                ~{"--cb_tag " + cb_tag } \
                ~{"--umi_tag " + umi_tag } \
                ~{"--max_promiscuity " + max_promiscuity } \
                ~{"--min_pct_dom_promiscuity " + min_pct_dom_promiscuity } \
                ~{"--CPU " + cpu } \
                ~{vis_flag} \
                ~{"--left_fq " + illumina_left_fq} ~{"--right_fq " + illumina_right_fq } \
                -o ctat_LR_fusion_outdir \
                ~{no_ctat_mm2_flag} \
                ~{"--FI_extra_params " + FI_extra_params }

    # ctat-LR-fusion stops early without writing reports when phase 1 finds no fusion candidates,
    # so write header-only reports and an empty IGV archive to report no fusions found.
    if [ ! -e ctat_LR_fusion_outdir/ctat-LR-fusion.fusion_predictions.tsv ]; then
        echo "-no fusion predictions report generated, writing empty reports"
        header_prefix=$(printf '#FusionName\tnum_LR\tLeftGene\tLeftLocalBreakpoint\tLeftBreakpoint\tRightGene\tRightLocalBreakpoint\tRightBreakpoint\tSpliceType')
        for report in fusion_predictions fusion_predictions.preliminary; do
            printf '%s\tLR_accessions\tLR_FFPM\tannots\n' "${header_prefix}" > ctat_LR_fusion_outdir/ctat-LR-fusion.${report}.tsv
            printf '%s\tLR_FFPM\tannots\n' "${header_prefix}" > ctat_LR_fusion_outdir/ctat-LR-fusion.${report}.abridged.tsv
        done
    fi


    mv ctat_LR_fusion_outdir/ctat-LR-fusion.fusion_predictions.preliminary.tsv ~{sample_name}.ctat-LR-fusion.fusion_predictions.preliminary.tsv
    mv ctat_LR_fusion_outdir/ctat-LR-fusion.fusion_predictions.preliminary.abridged.tsv ~{sample_name}.ctat-LR-fusion.fusion_predictions.preliminary.abridged.tsv
  
    mv ctat_LR_fusion_outdir/ctat-LR-fusion.fusion_predictions.tsv ~{sample_name}.ctat-LR-fusion.fusion_predictions.tsv
    mv ctat_LR_fusion_outdir/ctat-LR-fusion.fusion_predictions.abridged.tsv ~{sample_name}.ctat-LR-fusion.fusion_predictions.abridged.tsv 

    # single-cell reads are named CB^UMI^readname. If all the fusion reads are named this way, generate the
    # cell and umi-deduplicated summaries. Otherwise (bulk data, or no fusions), they are skipped.
    is_single_cell=$(python3 -c 'if True:  # (keeps this valid regardless of leading indentation)
        import sys
        with open(sys.argv[1]) as fh:
            acc_col = next(fh).rstrip("\n").split("\t").index("LR_accessions")
            accs = [acc for line in fh for acc in line.rstrip("\n").split("\t")[acc_col].split(",") if acc not in ("", ".", "NA")]
        print("true" if accs and all(acc.count("^") >= 2 for acc in accs) else "false")
    ' ~{sample_name}.ctat-LR-fusion.fusion_predictions.tsv)

    if [ "${is_single_cell}" = "true" ]; then
        "$(dirname "$(readlink -f "$(which ctat-LR-fusion)")")"/util/sc/fusion_cell_umi_summary.py \
            --fusions ~{sample_name}.ctat-LR-fusion.fusion_predictions.tsv \
            --output_prefix ~{sample_name}.ctat-LR-fusion.sc

        gzip ~{sample_name}.ctat-LR-fusion.sc.fusion_summary.tsv \
             ~{sample_name}.ctat-LR-fusion.sc.cell_fusion_counts.tsv \
             ~{sample_name}.ctat-LR-fusion.sc.read_umi_assignments.tsv
    else
        echo "-no fusion reads, or not all named as CB^UMI^readname, skipping single-cell summaries"
    fi

    gzip ~{sample_name}.ctat-LR-fusion.fusion_predictions.preliminary.tsv \
         ~{sample_name}.ctat-LR-fusion.fusion_predictions.preliminary.abridged.tsv \
         ~{sample_name}.ctat-LR-fusion.fusion_predictions.tsv \
         ~{sample_name}.ctat-LR-fusion.fusion_predictions.abridged.tsv

    if [ -e ctat_LR_fusion_outdir/ctat-LR-fusion.fusion_inspector_web.html ]; then
        mv ctat_LR_fusion_outdir/ctat-LR-fusion.fusion_inspector_web.html ~{sample_name}.ctat-LR-fusion.fusion_inspector_web.html
    fi

    if [ -d ctat_LR_fusion_outdir/fusion_intermediates_dir/IGV_prep ]; then
        mv ctat_LR_fusion_outdir/fusion_intermediates_dir/IGV_prep/igv.genome.fa ~{sample_name}.ctat-LR-fusion.igv.genome.fa
        mv ctat_LR_fusion_outdir/fusion_intermediates_dir/IGV_prep/igv.genome.fa.fai ~{sample_name}.ctat-LR-fusion.igv.genome.fa.fai
        mv ctat_LR_fusion_outdir/fusion_intermediates_dir/IGV_prep/igv.annot.gtf ~{sample_name}.ctat-LR-fusion.igv.annot.gtf
        mv ctat_LR_fusion_outdir/fusion_intermediates_dir/IGV_prep/igv.annot.bed ~{sample_name}.ctat-LR-fusion.igv.annot.bed
        mv ctat_LR_fusion_outdir/fusion_intermediates_dir/IGV_prep/igv.LR.sorted.bam ~{sample_name}.ctat-LR-fusion.igv.LR.sorted.bam
        mv ctat_LR_fusion_outdir/fusion_intermediates_dir/IGV_prep/igv.LR.sorted.bam.bai ~{sample_name}.ctat-LR-fusion.igv.LR.sorted.bam.bai
        mv ctat_LR_fusion_outdir/fusion_intermediates_dir/IGV_prep/igv.pfam.bed ~{sample_name}.ctat-LR-fusion.igv.pfam.bed
        mv ctat_LR_fusion_outdir/fusion_intermediates_dir/IGV_prep/igv.seqsimilar.bed ~{sample_name}.ctat-LR-fusion.igv.seqsimilar.bed
        mv ctat_LR_fusion_outdir/fusion_intermediates_dir/IGV_prep/igv.LR.breakoint.roi.bed ~{sample_name}.ctat-LR-fusion.igv.LR.breakoint.roi.bed

        tar -zcvhf ~{sample_name}.ctat-LR-fusion.igv.tar.gz ~{sample_name}.ctat-LR-fusion.igv.*
    else
        # no fusion candidates, so no IGV files
        tar -zcvf ~{sample_name}.ctat-LR-fusion.igv.tar.gz -T /dev/null
    fi
    

    
    >>>
    
    output {
      File fusion_report="~{sample_name}.ctat-LR-fusion.fusion_predictions.tsv.gz"
      File fusion_report_abridged="~{sample_name}.ctat-LR-fusion.fusion_predictions.abridged.tsv.gz"

      File prelim_fusion_report="~{sample_name}.ctat-LR-fusion.fusion_predictions.preliminary.tsv.gz"
      File prelim_fusion_report_abridged="~{sample_name}.ctat-LR-fusion.fusion_predictions.preliminary.abridged.tsv.gz"

      File? fusion_report_html="~{sample_name}.ctat-LR-fusion.fusion_inspector_web.html"
      File igv_tar="~{sample_name}.ctat-LR-fusion.igv.tar.gz"

      # only for single-cell inputs
      File? sc_fusion_summary="~{sample_name}.ctat-LR-fusion.sc.fusion_summary.tsv.gz"
      File? sc_cell_fusion_counts="~{sample_name}.ctat-LR-fusion.sc.cell_fusion_counts.tsv.gz"
      File? sc_read_umi_assignments="~{sample_name}.ctat-LR-fusion.sc.read_umi_assignments.tsv.gz"
    }
    

    runtime {
            docker: "~{docker}"
            disks: "local-disk " + disk_space + " HDD"
            memory: "~{memory}"
            cpu: cpu
            preemptible: preemptible
            maxRetries: maxRetries
    }
}

