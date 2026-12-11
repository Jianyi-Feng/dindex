# Figure scripts

## Production scripts (`figures/scripts/`)

| File | What it renders |
|---|---|
| `scripts/build_main.py` | Main Figs. 1-5 (`fig1()` ... `fig5()`) |
| `scripts/build_ed.py` | Extended Data Figs. 1-9 (`ed1()` ... `ed9()`) |
| `scripts/gvstyle.py` | House style: colours, figure sizes, rcParams, `save()` |
| `scripts/qa_figures.py` | Checks every rendered PDF (89/183 mm wide, text 5-7 pt, Arial) |
| `scripts/build_supp.py` | Supplementary Figs. 1-5 (`s1()` ... `s5()`); S6 is an author-drawn asset |
| `scripts/check_render_env.py` | Verifies the Python dependencies and that Arial is installed |

```bash
python figures/scripts/build_main.py          # all main figures
python figures/scripts/build_main.py 2 4      # only Figs. 2 and 4
python figures/scripts/build_ed.py            # all Extended Data figures
python figures/scripts/build_supp.py 1 2 3 4 5   # Supplementary Figs. 1-5
python figures/scripts/qa_figures.py          # check the PDFs written to outputs/
```

The scripts read the deposited per-panel source-data workbooks in
`processed_tables/figure_source_data/` and write into `outputs/figures/`; `scripts/README.md` maps every
figure to its input sheets and lists the optional external inputs with their deposited fallbacks.

## Supplementary Figures

Supplementary Figs. 1-5 are rendered by `scripts/build_supp.py`. The phylogenies and the gene-presence
matrix (S1, S2) are built from the deposited tree files and the trait table; the projected components and
the zonal/band trajectories (S3) combine the deposited 2 degree model-average fields with the per-model
gridded maps in `processed_tables/figure_source_data/SupplementaryFig3_model_maps.npz`; the pN/pS panel (S4)
reads the deposited test tables; the association network (S5) reads the deposited edge and node tables.
Supplementary Figs 1-5 are generated from the deposited source-data workbooks.
The submitted documents in the manuscript package carry the final versions of all six.

## Rendering environment

The published PDFs were rendered with matplotlib 3.11.2 and Arial; `requirements.txt` pins matplotlib.
Arial is a licensed font and is not included - install it on the render host (e.g.
`ttf-mscorefonts-installer`, or copy the four Arial faces into `~/.fonts` and run `fc-cache -f -v`).
`scripts/check_render_env.py` verifies both.
