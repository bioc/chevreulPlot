data("tiny_sce")

test_that("normalized_counts divides by centered size factors", {
    object <- altExp(tiny_sce, "transcript")
    raw <- as.matrix(counts(object))
    sizeFactors(object) <- NULL
    size_factors <- unname(colSums(raw) / mean(colSums(raw)))
    expected <- t(t(raw) / size_factors)
    expect_equal(as.matrix(normalized_counts(object, log = FALSE)), expected)
    expect_equal(as.matrix(normalized_counts(object)), log2(expected + 1))

    sizeFactors(object) <- rep(c(1, 3), length.out = ncol(object))
    expect_equal(unname(as.matrix(normalized_counts(object, log = FALSE))[, 1]), 
                 unname(raw[, 1] * 2), tolerance = 0.01)
})

test_that("plot_transcript_composition works for a single transcript", {
    nrl <- genes_to_transcripts("NRL")
    nrl <- nrl[nrl %in% rownames(altExp(tiny_sce, "transcript"))]
    altExp(tiny_sce, "transcript") <- 
        altExp(tiny_sce, "transcript")[nrl[1], ]
    sizeFactors(altExp(tiny_sce, "transcript")) <- rep(1, ncol(tiny_sce))
    result <- plot_transcript_composition(tiny_sce, "NRL", "gene_snn_res.1")
    expect_identical(as.character(unique(result$data$transcript)), nrl[1])
})
