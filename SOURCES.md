# Structural sources and implementation

- Crambin, PDB [1CRN](https://www.rcsb.org/structure/1CRN), DOI [10.2210/pdb1CRN/pdb](https://doi.org/10.2210/pdb1CRN/pdb). C-alpha coordinates for all 46 residues and HELIX/SHEET intervals are transcribed from the [deposited PDB file](https://files.rcsb.org/view/1CRN.pdb). Source publications and original depositors are listed in the PDB record. The rendering is an original, simplified C-alpha ribbon, not an all-atom representation; dashed gold marks link C-alpha sites of annotated disulfide pairs, not sulfur atom positions.
- Trp-cage, PDB [1L2Y](https://www.rcsb.org/structure/1L2Y), Neidigh et al., *Designing a 20-residue protein*, DOI [10.1038/nsb798](https://doi.org/10.1038/nsb798). Optional live viewer fetches deposited coordinates at runtime.
- Human antibody b12, PDB [1HZH](https://www.rcsb.org/structure/1HZH). Optional live viewer fetches deposited coordinates at runtime.
- Live full-coordinate views use [3Dmol.js](https://3dmol.org/). Internet access and WebGL are required for the optional full-coordinate models. The default 1CRN viewer works without external libraries or network requests. The visualizations show rigid viewing rotations, not simulations or newly designed structures.
- Regenerate SVG graphics and local 3D geometry: `python -m pip install numpy fonttools` then `python scripts/build_design.py`.
- GitHub README uses SVG with SMIL animation. Rendering and motion depend on GitHub/browser behavior; first frame is available without animation. No generated raster or GIF assets are included.
- GitHub Pages: Settings → Pages → Deploy from a branch → main → /docs → Save. Local preview: open `docs/index.html` in a modern browser. The README's molecular lab button becomes functional after Pages deployment.
- The Gmail link makes the requested address publicly visible. Remove it from README and docs if that is not desired.

## V7 design notes

The V7 ribbon uses an eight-sided rounded cross-section, depth-sorted faces, diffuse and specular shading, and 60 precomputed rigid-rotation views. Geometry remains derived from the same deposited Cα coordinates. The website renders the same mesh with Canvas; full atomic coordinates can be requested separately. The banner and buttons use vector outlines of selected text in Inter and Noto Serif; no font files are distributed. To regenerate with matching locally installed fonts, set `INTER_FONT_DIR` and `SERIF_FONT` to the corresponding local paths. A fallback to SVG text is provided if those fonts are unavailable. Website body typography uses locally available font families. The banner has a static first-frame fallback; live motion depends on GitHub and browser support.
