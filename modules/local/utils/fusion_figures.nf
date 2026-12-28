// Fragment of the report with figures and text, in the same format as those of the QUARTO processes:
// a directory with a .qmd file and the figures. The Quarto module only makes one fragment per figure,
// or tabs. The figures wider than ext.width are made smaller, to be light enough for the report
process FUSION_FIGURES {
    tag "${meta.id}"

    // Only needs python and pillow
    container "ghcr.io/msagniez/modules-containers/agfusion:latest"

    label "process_single_cpu"              // Label for mpgi drac cpu alloc
    label "process_low_memory"              // Label for mpgi drac memory alloc
    label "process_low_time"                // Label for mpgi drac time alloc

    input:
    // text: markdown, where the figures are given by their name. name: unique in the report
    tuple val(meta), path(figures, stageAs: 'figures/*'), val(text), val(name)

    output:
    tuple val(meta), path("${name}_inputs"), emit: fragment

    script:
    def width = task.ext.width ?: 3000
    """
    resize_figures.py ${width} ${name}_inputs ${figures}

    cat > ${name}_inputs/${name}.qmd <<'END_REPORT'
${text}
END_REPORT
    """
}
