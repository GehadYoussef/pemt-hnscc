Figures 2 and 5

From this directory, use Rscript --vanilla redraw25.R to draw both figures at 600 dpi from the seven tab-separated input tables. The script uses base R and Cairo graphics.

To derive the plotting tables from the expression study repository, use python extract25.py PROJECT, where PROJECT is the directory containing config and results. Python 3.9 or later is required.

python audit_annotations.py PROJECT compares the TISCH2 source cell annotations with the classifier labels by cell identifier. It also requires the source cell metadata in data/raw/single_cell/HNSC_GSE103322. Figure 1a uses major-lineage assignments. Figure 2b uses cell counts after harmonisation of source and lineage annotations.
