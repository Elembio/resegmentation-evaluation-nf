process RESEGMENTATION {
    tag "$meta.id"
    label 'process_high'

    container "${params.reseg_container_url}:${params.reseg_container_tag}"

    input:
    tuple val(meta), path(run_params, stageAs: 'run/RunParameters.json'), path(panel, stageAs: 'run/Panel.json'), path(run_manifest, stageAs: 'run/RunManifest.json'), path(images, stageAs: 'images/*')
    path models_dir
    // each custom model gets its own staging folder, so files with the same name (e.g. two called "model") do not collide
    path custom_cpsam,   stageAs: 'custom_cpsam/*'
    path custom_cp3_3ch, stageAs: 'custom_cp3_3ch/*'
    path custom_cp3_2ch, stageAs: 'custom_cp3_2ch/*'

    output:
    // out/<run_name>/ also holds <run_name>_results.zip (tile/well CSVs, plots); it stays in the work dir and is not published.
    // <run_name>_per_tile_outputs.zip (the per-tile detail that is not in the report) is published with the report.
    tuple val(meta), path("out/*/*-segmentation-model-evaluation.html"), emit: report
    tuple val(meta), path("out/*/SuggestedModelManifest.csv")       , emit: suggested_manifest
    tuple val(meta), path("out/*/*_per_tile_outputs.zip")           , emit: per_tile_zip
    path "versions.yml"                                             , emit: versions
    tuple val(meta), path("run.log")                                , emit: run_log

    when:
    task.ext.when == null || task.ext.when

    script:
    // Per nf-core convention, all user-configurable CLI flags are composed by
    // the consumer pipeline's conf/modules.config via task.ext.args.
    def args              = task.ext.args ?: ''
    def custom_cpsam_opt  = custom_cpsam   ? "--custom_cpsam_path ${custom_cpsam}"       : ''
    def custom_3ch_opt    = custom_cp3_3ch ? "--custom_cp3_3ch_path ${custom_cp3_3ch}"   : ''
    def custom_2ch_opt    = custom_cp3_2ch ? "--custom_cp3_2ch_path ${custom_cp3_2ch}"   : ''

    """
    logfile=run.log
    exec > >(tee \$logfile)
    exec 2>&1

    echo "Executing evaluate_segmentation_models.py..."
    echo "Container: ${task.container}"

    mkdir -p out
    # Rebuild run/Projection/Well<loc>/ from the flat images/ staging folder: each image's tile id is in its name and
    # its well comes from RunParameters.json (a loop, not one line per image, so the task script and log stay short)
    python - <<'STAGE_PROJECTION'
import json, os, re
well_of = {t['Name']: w['WellLocation'] for w in json.load(open('run/RunParameters.json')).get('Wells', []) for t in w.get('Tiles', [])}
for name in sorted(os.listdir('images')):
    m = re.search(r'_(L[0-9]+R[0-9]+C[0-9]+S[0-9]+)_', name)
    if not m or m.group(1) not in well_of:
        raise SystemExit('Cannot place image in a well: ' + name)
    folder = 'run/Projection/Well' + well_of[m.group(1)]
    os.makedirs(folder, exist_ok=True)
    os.symlink('../../../images/' + name, folder + '/' + name)
STAGE_PROJECTION

    # The well masks (bin/masks, shipped with the pipeline's bin/ folder like bin/segmentation_report) sit next to the script
    script_dir=\$(dirname "\$(readlink -f "\$(command -v evaluate_segmentation_models.py)")")
    if [ -d "\$script_dir/masks" ]; then echo "Well masks: \$script_dir/masks"; else echo "WARNING: no well masks folder at \$script_dir/masks; image metrics will not be restricted to the well"; fi

    evaluate_segmentation_models.py \\
        ${args} \\
        --run_dir run \\
        --models_dir ${models_dir} \\
        --output_dir out \\
        ${custom_cpsam_opt} \\
        ${custom_3ch_opt} \\
        ${custom_2ch_opt}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed -e "s/Python //")
        cellpose: \$(python -c "import importlib.metadata as m; print(m.version('cellpose'))")
        torch: \$(python -c "import torch; print(torch.__version__)")
    END_VERSIONS
    """

    stub:
    """
    mkdir -p out/STUB
    touch out/STUB/STUB-segmentation-model-evaluation.html
    printf '[Wells]\\nWellLocation,WellLabel,CellType\\n\\n[RunValues]\\nKeyName,Value\\n' > out/STUB/SuggestedModelManifest.csv
    touch out/STUB/STUB_per_tile_outputs.zip
    touch run.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
        cellpose: stub
        torch: stub
    END_VERSIONS
    """
}
