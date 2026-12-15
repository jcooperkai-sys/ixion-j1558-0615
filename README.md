# Ixion J1558+0615

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25219910.svg)](https://doi.org/10.5281/zenodo.25219910)

**A Quasar at z = 2.57 Centered on a Giant Disk with Two-armed Structure in Roman Commissioning Images**

Jeffery Eckert, Independent Researcher (hello@jcooperkai.com, ORCID [0009-0001-5157-6718](https://orcid.org/0009-0001-5157-6718))

Preprint: https://doi.org/10.5281/zenodo.25219910 (Zenodo, CC BY 4.0). Not peer reviewed and not submitted to a journal.

## Abstract

I present J155817.94+061502.2 (J1558+0615), which I call the Ixion Galaxy. It is an unobscured quasar at z_q = 2.5665 that lies at the center of a large, red, disk-like galaxy in six-band commissioning images from the Nancy Grace Roman Space Telescope. After subtraction of the quasar, extended light is detected in every band from 0.62 to 1.84 micron. It contains half of its F158 light within 1.04 arcsec (8.5 kpc at z_q), follows an exponential profile with a scale length of 4.7 kpc, and can be traced to 18 kpc. The galaxy is inclined by about 35 degrees, is lopsided, and shows a two-armed pattern whose phase winds by about 75 degrees between 4.5 and 14 kpc in both F158 and F184. Synthetic quasars with disks planted in the same image show that compact hosts are not mistaken for large ones and that the measured size is, if anything, too small. At z_q the stellar mass is log(M*/Msun) = 11.33 +- 0.12 and the half-light radius is about twice the mean for star-forming galaxies of that mass. The black hole mass from C IV is log(M_BH/Msun) ~ 9.0 with a systematic uncertainty of 0.4 dex, and the Eddington ratio was about 0.07 in 2021-2022. The quasar brightened by 1.2-1.5 mag between 2003 and 2008 and had faded by about 1 mag by 2026 September. I find no excess of galaxies around it at 2.2 <= z_phot <= 2.9. An absorber with log N_HI = 20.1 (+0.3/-0.4) at z_abs = 2.2739 lies in front of the quasar. The disk has no spectrum, so its redshift is not established. Its colors exclude z < 1.8 but do not distinguish between z_q and z_abs. Its alignment with the quasar, the unreddened quasar spectrum, and the low column density of the absorber favor the quasar host. A K-band spectrum would settle the question, because H-alpha falls at 2.341 micron for z_q and 2.149 micron for z_abs.

## What is here

| Folder | Contents |
|---|---|
| `paper/` | The paper as posted on Zenodo (PDF) and its AASTeX 7 LaTeX source with all figure PDFs (`paper/source/`). Build with `tectonic paper.tex`. |
| `code/` | Every script used for the Ixion analysis, as run (flat folder, exploratory style). See `code/README.md` for the order. |
| `data/` | Small derived products: Roman cutouts of the object in six bands, the DESI DR1 spectrum, LoTSS and VLASS radio cutouts, calibration star tables, catalog and archive query results. See `data/README.md`. |
| `figures/` | The paper's figures as PNG, plus the study figures. |
| `notes/` | The working notes: the object summary and the full study with corrected numbers. |
| `DATA_ACCESS.md` | Where every public input comes from, and how to fetch what is not stored here. |

## Reproduce

1. Python 3.9 or later, then `pip install -r requirements.txt`. The stellar-population fits also need python-fsps and its data (set `SPS_HOME`).
2. Make a working folder, copy or link `data/gd` and `data/cut` into it, and put `code/*.py` there (the scripts import each other and read `gd/` and `cut/` relative to the folder you run them in). Set `IXION_WORK` to the folder's path.
3. Fetch what is not stored (full Roman coadds, the survey-wide index tables): see `DATA_ACCESS.md`.
4. Run the scripts in the order in `code/README.md`. Figures for the paper come from `p_fig.py` and `p_map.py`.

## Not included, and why

- **Full-frame Roman coadds** (about 100 MB each, six bands) and a 78 MB wide cutout. They are public from MAST (Roman program 1020); `DATA_ACCESS.md` gives the file name pattern and `code/rc.py` fetches cutouts straight from the public copy.
- **Survey-wide index tables** (a list of all public Roman coadds, DESI quasars on Roman images and similar). They came from the wider search that found this object, were built in earlier steps whose scripts are not part of this release, and can be rebuilt from MAST and DESI.
- **Python pickle intermediates**, which are rebuilt by the scripts.
- **Other fields of Appendix A.** The flux-scale test was repeated in other Roman fields. Those positions belong to unpublished work and are withheld; `code/c_scale.py` runs the same test on the Ixion field.
- **Run logs.** No saved output of the original runs exists beyond the figures, notes and paper.

## Notes on the code

Per the paper's AI disclosure, the search and analysis code was written and run by an AI agent (Claude Opus 5.5) at the author's request, and the author takes responsibility for the content. The scripts are working scripts, not a polished package: short, dense, and tied to a particular folder layout. They have not been re-run for this release.

## Cite

See `CITATION.cff`. BibTeX:

```
@misc{Eckert2026Ixion,
  author = {Eckert, Jeffery},
  title  = {Ixion J1558+0615: A Quasar at z = 2.57 Centered on a Giant Disk with Two-armed Structure in Roman Commissioning Images},
  year   = {2026},
  doi    = {10.5281/zenodo.25219910},
  url    = {https://doi.org/10.5281/zenodo.25219910}
}
```

## Licenses

- Code (`code/`): MIT, see `LICENSE`.
- Paper, text, notes and figures: CC BY 4.0, see `LICENSE-CC-BY-4.0.txt`.
- `paper/source/aastex701.cls` is the AAS journal class, distributed under its own license (LPPL).
- Data in `data/` are derived from public archives (MAST, DESI, Legacy Surveys, LoTSS, VLASS, CFHT/CADC, and others). Follow each archive's acknowledgement and citation terms.
