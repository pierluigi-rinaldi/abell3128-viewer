# Abell 3128 – Roman WFI deep-zoom viewer

Pan-and-zoom browser view of the Abell 3128 field from Roman WFI (program 1061), with RA/Dec readout,
a go-to-coordinate box and toggleable markers for the F062 dropouts and LRD candidates.

Built with [OpenSeadragon](https://openseadragon.github.io/) from Deep Zoom (DZI) JPEG tile pyramids.

## Layers
- **Full field**: B = F146, G = F158, R = F213 (0.11"/px)
- **Dropout palette**: B = F062, G = F106, R = F158+F213 (0.055"/px)

## Building
1. `python make_dzi.py <rgb.jpg> viewer <name>` cuts an RGB JPEG into 512-px tiles (`viewer/<name>_files/`).
2. `python gen_viewer.py` writes `viewer/index.html` from `viewer_template.html`, putting in the layer WCS and the marker catalogs.
3. `./publish_pages.sh` copies `index.html` + the tile folders into a fresh single-commit `gh-pages` branch and force-pushes it.

The paths in `gen_viewer.py` point to the working directory on texel.
