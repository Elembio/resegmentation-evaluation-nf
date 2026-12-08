#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// Import local modules
include { RESEGMENTATION_SUBWORKFLOW } from './subworkflows/elembio/resegmentation/main'

// `params.run_dir` / `params.models_dir` are required, but the strict checks happen inside `workflow {}`
// so that `nextflow inspect` (which loads main.nf without params being set) can succeed.
workflow {

    def run_dir = (params.run_dir ?: '').replaceAll(/\/$/, '')
    def run_id  = params.id ?: (run_dir ? file(run_dir).name : 'unset')

    // Nextflow unwraps single-element JSON arrays to a scalar; guard before list operations
    def tile_names = params.tile_names instanceof List ? params.tile_names : (params.tile_names ? params.tile_names.toString().split(/[\s,]+/).toList() : [])
    def wells      = params.wells instanceof List ? params.wells.collect { it.toString() } : (params.wells ? params.wells.toString().split(/[\s,;]+/).toList() : [])
    def diameters  = params.reseg_diameter instanceof List ? params.reseg_diameter : (params.reseg_diameter != null && params.reseg_diameter != '' ? params.reseg_diameter.toString().split(/[\s,;]+/).toList() : [])
    def models     = params.reseg_models instanceof List ? params.reseg_models : (params.reseg_models ? params.reseg_models.toString().split(/[\s,;]+/).toList() : [])

    log.info """\
 ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
   R E S E G M E N T A T I O N - N F
 ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
 ▸ Run Info
 ──────────────────────────────────────────────────────────────────────
   run_dir:    ${run_dir}
   run_id:     ${run_id}
   models_dir: ${params.models_dir}
   outdir:     ${params.outdir}

 ▸ Evaluation
 ──────────────────────────────────────────────────────────────────────
   wells:               ${wells ?: 'all wells'}
   tile_names:          ${tile_names ?: 'default (8 random tiles per well / tissue section)'}
   random_seed:         ${params.reseg_random_seed ?: 'N/A'}
   crop_mode:           ${params.reseg_crop_mode}${params.reseg_crop_mode == 'crop' ? " (${params.reseg_crop_size} px)" : ''}
   region_size:         ${params.reseg_region_size ?: 'default'}
   run_type:            ${params.reseg_run_type ?: 'auto-detected'}
   models:              ${models ?: 'all'}
   diameter (Other):    ${diameters ?: 'auto'}${diameters && params.reseg_diameter_channels ? " (${params.reseg_diameter_channels})" : ''}
   skip_2ch:            ${params.reseg_skip_2ch}
   nuclear_outlines:    ${params.reseg_nuclear_outlines}
   gpu:                 ${params.reseg_gpu}

 ▸ Custom models (type detected from the weights)
 ──────────────────────────────────────────────────────────────────────
   CPSAM:     ${params.reseg_custom_cpsam_path ?: 'N/A'}  name: ${params.reseg_custom_cpsam_name ?: 'file name'}
   CP3 (3ch): ${params.reseg_custom_cp3_3ch_path ?: 'N/A'}  name: ${params.reseg_custom_cp3_3ch_name ?: 'file name'}  diameter: ${params.reseg_custom_cp3_3ch_diameter ?: 'auto'}
   CP3 (2ch): ${params.reseg_custom_cp3_2ch_path ?: 'N/A'}  name: ${params.reseg_custom_cp3_2ch_name ?: 'file name'}  diameter: ${params.reseg_custom_cp3_2ch_diameter ?: 'auto'}

 ▸ Container
 ──────────────────────────────────────────────────────────────────────
   container:           ${params.reseg_container_url}:${params.reseg_container_tag}
 ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
 """

    if (!params.run_dir) {
        exit 1, "ERROR: 'params.run_dir' must be set."
    }
    if (!file(params.run_dir).exists()) {
        exit 1, "ERROR: Specified 'params.run_dir' does not exist: ${params.run_dir}"
    }
    if (!params.models_dir) {
        exit 1, "ERROR: 'params.models_dir' must be set (folder with the Cellpose model files)."
    }
    def custom_fields = [
        [field: 'cpsam',   label: 'CPSAM'],
        [field: 'cp3_3ch', label: 'CP3 (3ch)'],
        [field: 'cp3_2ch', label: 'CP3 (2ch)'],
    ]
    custom_fields.each { cf ->
        def path     = params["reseg_custom_${cf.field}_path"]
        def name     = params["reseg_custom_${cf.field}_name"]
        def diameter = params["reseg_custom_${cf.field}_diameter"]
        if (!path && (name || diameter != null)) {
            exit 1, "ERROR: the ${cf.label} custom model name / diameter need 'params.reseg_custom_${cf.field}_path'."
        }
        if (diameter != null && !(diameter.toString().isNumber() && diameter.toString().toDouble() > 0)) {
            exit 1, "ERROR: 'params.reseg_custom_${cf.field}_diameter' must be a positive number, got '${diameter}'."
        }
    }
    if (params.reseg_custom_cpsam_diameter != null) {
        exit 1, "ERROR: 'params.reseg_custom_cpsam_diameter' is not allowed: Cellpose-SAM models ignore the diameter."
    }
    if (params.reseg_skip_2ch && params.reseg_custom_cp3_2ch_path) {
        log.warn "'params.reseg_custom_cp3_2ch_path' is only used on 2-channel runs when 'params.reseg_skip_2ch' is set; on a 3-channel run the evaluation will stop with an error."
    }
    def custom_names = custom_fields.collect { cf ->
        def path = params["reseg_custom_${cf.field}_path"]
        params["reseg_custom_${cf.field}_name"] ?: (path ? file(path.toString()).name : null)
    }.findAll()
    if (custom_names.size() != custom_names.toSet().size()) {
        exit 1, "ERROR: the custom model names must be unique (a name left empty is the uploaded file name), got ${custom_names}."
    }
    def reserved_names = ['HELA', 'HCT116', 'HEK293', 'HEPG2', 'HUVEC', 'JURKAT', 'MCF7', 'PC3', 'SHSY5Y', 'PBMC', 'IPSCWT', 'FIBROBLAST', 'BREAST', 'COLON', 'LUNG', 'PANCREAS', 'LIVER', 'OTHER', 'CPSAM', 'DEFAULT', 'DEFAULT_TISSUE']
    custom_names.each { n ->
        if (n ==~ /.*\((2|3)ch\).*/ || n.contains(', diam=')) {
            exit 1, "ERROR: the custom model name '${n}' cannot contain '(2ch)', '(3ch)' or ', diam=' (the report adds those to its row labels)."
        }
        if (n.toUpperCase() in reserved_names) {
            exit 1, "ERROR: the custom model name '${n}' is the name of a built-in model (${reserved_names.findAll { it != 'DEFAULT' && it != 'DEFAULT_TISSUE' }.collect { it == 'OTHER' ? 'Other' : it }}); choose a different name."
        }
    }
    def any_custom = custom_fields.any { params["reseg_custom_${it.field}_path"] }
    if (params.reseg_region_size != null && !any_custom) {
        exit 1, "ERROR: 'params.reseg_region_size' can only be changed together with a custom model."
    }
    if (params.reseg_run_type && !(params.reseg_run_type in ['cells', 'tissue'])) {
        exit 1, "ERROR: 'params.reseg_run_type' must be 'cells' or 'tissue', got '${params.reseg_run_type}'."
    }
    def cell_models   = ['HELA', 'HCT116', 'HEK293', 'HEPG2', 'HUVEC', 'JURKAT', 'MCF7', 'PC3', 'SHSY5Y', 'PBMC', 'IPSCWT', 'FIBROBLAST']
    def tissue_models = ['BREAST', 'COLON', 'LUNG', 'PANCREAS', 'LIVER']
    def valid_models  = (params.reseg_run_type == 'cells' ? cell_models : params.reseg_run_type == 'tissue' ? tissue_models : cell_models + tissue_models) + ['OTHER', 'CPSAM']
    def bad_models    = models.findAll { !(it.toString().trim().toUpperCase() in valid_models) }
    if (bad_models) {
        exit 1, "ERROR: unknown model(s) in 'params.reseg_models': ${bad_models}. Choose from ${valid_models.collect { it == 'OTHER' ? 'Other' : it }}."
    }
    if (diameters.any { !(it.toString().isNumber() && it.toString().toDouble() > 0) }) {
        exit 1, "ERROR: 'params.reseg_diameter' (Diameter: Other) must be positive numbers, e.g. [40, 70], got ${diameters}."
    }
    if (params.reseg_diameter_channels && !(params.reseg_diameter_channels in ['2ch', '3ch'])) {
        exit 1, "ERROR: 'params.reseg_diameter_channels' must be '2ch' or '3ch', got '${params.reseg_diameter_channels}'."
    }
    if (params.reseg_diameter_channels && !diameters) {
        exit 1, "ERROR: 'params.reseg_diameter_channels' needs 'params.reseg_diameter' (Diameter: Other)."
    }
    if (diameters && models && !models.any { it.toString().trim().equalsIgnoreCase('other') }) {
        exit 1, "ERROR: 'params.reseg_diameter' (Diameter: Other) needs the Other model, but it is not in 'params.reseg_models'."
    }
    if (!(params.reseg_crop_mode in ['full', 'crop'])) {
        exit 1, "ERROR: 'params.reseg_crop_mode' must be 'full' or 'crop', got '${params.reseg_crop_mode}'."
    }
    if (!(params.reseg_gpu?.toString() in ['auto', 'true', 'false'])) {
        exit 1, "ERROR: 'params.reseg_gpu' must be 'auto', 'true' or 'false', got '${params.reseg_gpu}'."
    }

    // Stage only what the script reads from run_dir, so remote (e.g. s3://) run folders work: RunParameters.json,
    // Panel.json, RunManifest.json and the Projection TIFFs of the requested tiles. ALL / RANDOM / SINGLE_TILE / no tile_names (default random draw) stage every tile of the selected wells.
    def run_params   = file("${run_dir}/RunParameters.json", checkIfExists: true)
    def panel        = file("${run_dir}/Panel.json", checkIfExists: true)
    // RunManifest.json gives the well names / cell types and is the base of SuggestedModelManifest.csv: required
    def run_manifest = file("${run_dir}/RunManifest.json")
    if (!run_manifest.exists()) {
        exit 1, "ERROR: '${run_dir}/RunManifest.json' not found. The run manifest is required: it is the base of SuggestedModelManifest.csv, which holds the suggested model per well."
    }
    def well_by_tile = [:]
    (new groovy.json.JsonSlurper().parseText(run_params.text).Wells ?: []).each { well ->
        (well.Tiles ?: []).each { tile -> well_by_tile[tile.Name] = well.WellLocation }
    }
    def bad_wells = wells.findAll { !(it in well_by_tile.values()) }
    if (bad_wells) {
        exit 1, "ERROR: unknown well(s) in 'params.wells': ${bad_wells}. Wells in this run: ${well_by_tile.values().toSet().sort()}."
    }
    // Only the selected wells (all wells when 'wells' is empty) are considered from here on
    if (wells) {
        well_by_tile = well_by_tile.findAll { tile, loc -> loc in wells }
    }
    def tile_keywords = ['ALL', 'RANDOM', 'SINGLE_TILE']
    def stage_all = !tile_names || (tile_names.size() == 1 && tile_names[0].toUpperCase() in tile_keywords)
    def outside   = !stage_all ? tile_names.findAll { !well_by_tile.containsKey(it) } : []
    if (outside) {
        exit 1, (wells ? "ERROR: tile(s) ${outside} are not in the selected wells ${wells} (or not in this run)."
                       : "ERROR: tile(s) ${outside} are not in this run.")
    }
    def wanted    = stage_all ? well_by_tile.keySet() : tile_names.findAll { well_by_tile.containsKey(it) }
    def images    = []
    wanted.groupBy { well_by_tile[it] }.each { loc, tiles ->
        def patterns = stage_all ? ['CP*.tif*'] : tiles.collect { "CP*_${it}_*.tif*" }
        def well_images = patterns.collectMany { files("${run_dir}/Projection/Well${loc}/${it}") }
        images.addAll(well_images)
    }

    // Build channels
    def meta = [id: run_id]
    ch_run_dir          = channel.value([meta, run_params, panel, run_manifest, images])
    ch_models_dir       = channel.value(file(params.models_dir, checkIfExists: true, type: 'dir'))
    ch_custom_cpsam     = params.reseg_custom_cpsam_path   ? channel.value(file(params.reseg_custom_cpsam_path, checkIfExists: true))   : channel.value([])
    ch_custom_cp3_3ch   = params.reseg_custom_cp3_3ch_path ? channel.value(file(params.reseg_custom_cp3_3ch_path, checkIfExists: true)) : channel.value([])
    ch_custom_cp3_2ch   = params.reseg_custom_cp3_2ch_path ? channel.value(file(params.reseg_custom_cp3_2ch_path, checkIfExists: true)) : channel.value([])

    RESEGMENTATION_SUBWORKFLOW (
        ch_run_dir,
        ch_models_dir,
        ch_custom_cpsam,
        ch_custom_cp3_3ch,
        ch_custom_cp3_2ch
    )
}
