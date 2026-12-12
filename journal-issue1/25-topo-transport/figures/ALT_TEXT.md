# Alternative text for figures

Figures are PNG at 300 dpi (`figures/`), made by `code/11_figures.py`. Width x height in pixels: fig1 2160x810, fig2 2220x900, fig3 2160x870, fig4 2220x900.

## figures/figure1_designs.png

Three scatter plots of 40 simulated studies in two effect modifiers: a filled disc, an annulus with an empty centre, and two separate small clusters. Markers show safe targets inside the cloud, targets outside the convex hull, and targets inside the hull but in the empty centre of the annulus or between the two clusters.

## figures/figure2_detection.png

Three panels of grouped bars showing the proportion of targets flagged by four checks for k = 40. For targets in the annulus centre, the hull flags almost none, the distance check and the certificate flag the same amount, rising from 3 per cent at inner radius 0.3 to 36 per cent at 0.7, and the GAP label alone at most 5 per cent. For targets between two clusters, all checks flag almost none. For safe targets, the hull and distance check flag 26 to 34 per cent and the certificate 16 to 22 per cent.

## figures/figure3_coverage.png

Two panels of bars showing 95 per cent interval coverage for safe, outside-hull and empty-region targets, split into no check, passed by the certificate and flagged by the certificate. With a linear effect surface coverage is about 94 per cent everywhere. With a curved surface coverage is 80 per cent for safe targets and 11 to 14 per cent for outside-hull and empty-region targets, with passed empty-region targets at 13.5 per cent and flagged at 3.9 per cent.

## figures/figure4_real.png

Left: horizontal bars for six real modifier pairs showing the proportion of leave-one-study-out targets flagged by the hull and by the certificate, from 3 to 54 per cent. Right: mean squared standardised prediction error for targets passing and flagged by the certificate; most points lie near the calibrated value of 1, with BCG flagged targets at 5.1.
