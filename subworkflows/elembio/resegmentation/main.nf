//
// RESEGMENTATION: Compare and rank Cellpose segmentation models on run tiles
//

include { RESEGMENTATION } from '../../../modules/elembio/resegmentation/main'

workflow RESEGMENTATION_SUBWORKFLOW {

    take:
    ch_run_dir              // channel: [ [meta], RunParameters.json, Panel.json, RunManifest.json, [images] ]
    ch_models_dir           // channel: models directory
    ch_custom_cpsam         // channel: custom Cellpose-SAM model file (optional)
    ch_custom_cp3_3ch       // channel: custom Cellpose v3 3ch model file (optional)
    ch_custom_cp3_2ch       // channel: custom Cellpose v3 2ch model file (optional)

    main:

    ch_versions = Channel.empty()

    RESEGMENTATION (
        ch_run_dir,
        ch_models_dir,
        ch_custom_cpsam,
        ch_custom_cp3_3ch,
        ch_custom_cp3_2ch
    )

    ch_versions = ch_versions.mix(RESEGMENTATION.out.versions)

    emit:
    report                  = RESEGMENTATION.out.report                    // channel: [ [meta], html ]
    suggested_manifest      = RESEGMENTATION.out.suggested_manifest        // channel: [ [meta], csv ]
    per_tile_zip            = RESEGMENTATION.out.per_tile_zip              // channel: [ [meta], zip ]
    run_log                 = RESEGMENTATION.out.run_log                   // channel: [ [meta], log ]
    versions                = ch_versions                                  // channel: versions.yml
}
