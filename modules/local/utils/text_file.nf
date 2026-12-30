// Write a text to a file, by Nextflow itself: no container nor job. Unlike collectFile, which waits for all
// the items of a channel, each file is available at once
process TEXT_FILE {
    tag "${name}"
    label 'local'

    input:
    tuple val(meta), val(name), val(text)

    output:
    tuple val(meta), path("${name}"), emit: file

    exec:
    task.workDir.resolve(name).text = text
}
