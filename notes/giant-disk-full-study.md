# Full study: the Quasar in a Giant Disk (Ixion Galaxy, Ixion J1558+0615)

Date: 2026-12-14. Public data only. The position is in [the main page](giant-disk-quasar.md) and is public since the [Zenodo preprint](https://doi.org/10.5281/zenodo.25219910) of 2026-12-14. The disk is a candidate until a spectrum of it exists.

## In short
1. A black hole of about a billion suns sits in the center of a wide, dusty disk of stars, seen about 2.5 billion years after the Big Bang.
2. The disk holds about 210 billion suns of stars (160 to 280). It is about twice as wide as normal galaxies of that weight then.
3. **New:** the black hole's light is unsteady. It jumped 3 to 4 times between spring 2003 and April 2008, stayed bright with smaller wiggles until at least 2019, and had fallen by more than half by September 2026.
4. **New:** Roman's public brightness values are wrong by up to 29% in these pictures. All numbers here are corrected with stars in the same pictures.
5. **New:** a group of galaxies lies in front of it, but its gravity enlarges the disk by only about 5 to 10%. The disk really is big.
6. **New:** no crowd of galaxies at its distance was found.
7. Still open: whether the disk is at the quasar's distance (redshift 2.57) or belongs to the gas cloud in front (2.27). The evidence favors the quasar. One spectrum decides it.

## 1. The black hole
| What | Value | How sure |
|---|---|---|
| Redshift | 2.5665 | Confirmed, DESI DR1 |
| Spectrum taken | 4 nights, May 2021 to May 2022, 1.2 hours in total | Archive record |
| Carbon IV line width | 6,260 +- 760 km/s | Measured |
| Mass | log 8.96, about 0.9 billion suns | Known to a factor of 2.5 by this method. Two other versions give 0.5 and 2.2 billion |
| Total power when the spectrum was taken | 8e45 erg/s, about 2 trillion suns | Standard conversion, good to about a factor of 2 |
| Feeding rate | about 1.5 suns a year, about 7% of its limit (3 to 13%) | Follows from the two rows above |
| Dust in front of it | under about 0.2 magnitudes | From its blue color |
| Radio | under 0.39 mJy at 144 MHz and about 0.45 mJy at 3 GHz (3 sigma) | Not a strong jet. Weak jets are not ruled out |
| X-rays, ultraviolet | no source in the catalogs checked. No pointed X-ray image | Not deep enough to say more |

### Its light changed a lot
![Brightness from 2003 to 2026, and the galaxies around it](../figures/giant-disk-history.png)

| When | Red light (microjansky) | Source |
|---|---|---|
| Spring 2003, four passes | 3.2 to 4.3 | SDSS |
| April 2008, five pictures | 12.1 | Canada-France-Hawaii Telescope (CFHT), public |
| About 2012 | 9.4 | Pan-STARRS |
| 2014 to 2019 | 10.6 to 12.6 | CFHT and NOIRLab telescopes, dated exposures |
| 2021 to 2022 | about 8 | From the DESI spectrum |
| September 2026 | 4.9 quasar alone, 6.8 with the disk | Roman, corrected |

- **Checks:** 2 to 7 ordinary stars per SDSS pass read 0.83 to 0.99 of their later brightness, so SDSS was not simply reading low by a factor of three. The Roman value is tied to stars in the same picture. The disk is counted in the second Roman value, and even that is 40% below the 2014 to 2019 level.
- **CFHT:** 44 to 55 stars in each 2008 picture agree with their later brightness to 2 to 3%. Green light was 10.4 in 2008, 8.1 in 2011 and 11.0 in 2015, so it also wiggles by 20 to 30% (`d_cfht.py`, `d_mp.py`). Green light in 2003 was only 1.5 to 3.2. One 2012 picture was cloudy and not used.
- The bands are similar but not identical, so each step is good to about 10 to 15%.
- For the quasar itself the rise took under 1.5 years and the fall about 2 years, because time there looks stretched 3.6 times.
- Swings this large are uncommon but known: about 10% of quasars change by more than one magnitude over 15 years ([Rumbaugh et al. 2018](https://arxiv.org/abs/1706.07875)).
- **Why it helps:** Roman caught the quasar while faint, which makes its galaxy easier to see. The black hole mass uses the 2021 to 2022 light.
- WISE could not test this. The object is too faint in its single scans.

## 2. The disk
![Starlight, color, stars and dust across the disk](../figures/giant-disk-maps.png)

Corrected light, in microjansky:

| Band | Quasar | Disk, total |
|---|---|---|
| F062 | 4.9 | 1.9 |
| F087 | 5.1 | 3.7 |
| F106 | 6.8 | 4.9 |
| F129 | 5.9 | 8.9 |
| F158 | 5.7 | 15.4 |
| F184 | 6.0 | 19.5 |

- **Size:** half the light inside 8.5 kpc (28,000 light years), 80% inside 12.6, traces to about 18. Normal star-forming galaxies of this weight then have about 4.4 ([van der Wel et al. 2014](https://arxiv.org/abs/1404.2844)), so it is in the largest 7% or so.
- **Shape:** tilt about 35 degrees. Light spread is that of a plain disk (concentration 2.3). It is lopsided (asymmetry 0.2), and the two-fold pattern keeps one angle from 3 to 7 kpc before it starts to wind. That hints at a short bar or oval center, but the tilt can also do part of this. Not proven.
- **Two-armed pattern:** winds about 75 degrees between 4.5 and 14 kpc, separately in F158 and F184. The arms open at about 36 degrees, looser than most spirals nearby. A disturbed disk can also look like this.
- **Stars:** log 11.33 (11.21 to 11.45) at redshift 2.57 with WISE added. If the disk is at 2.27: 11.34. Roman alone gives 11.26 and 11.21.
- **Inside out:** stars thin out by about 2.7 times from 5 kpc to 11 kpc. Dust falls from 1.8 to about 1.2 to 1.5 magnitudes. Both are normal for a real disk. The outermost squares in the maps are noise and not used. The center is hidden by the quasar.
- **Star birth:** colors want 300 to 900 suns a year. The radio limit allows up to about 470. Treat this as "hundreds, poorly known".
- **Clumps:** six bright knots besides the arms. Their colors were measured again with all bands at the same sharpness (`f_clumps.py`). Together they fit 2.27 a little better than 2.57 (chi-square 26 against 31), and 1.5 better than both (13), which the disk as a whole rules out. So they do not settle the distance, and some may be foreground.
- **Size test:** disks of known size were planted next to a fake quasar in the same picture (`f_inject.py`). Small ones never come out as large as this. One of 8.5 kpc comes out at 7.7, so the real size may be a little larger than 8.5.
- **Black hole against galaxy:** 0.4% of the weight of the stars. That is close to the usual share for bulges nearby, so this pair is not lopsided like many early quasars.

## 3. Around it and in front of it
- **No crowd at its distance.** Colors place 50 galaxies brighter than magnitude 24.5 at redshift 2.2 to 2.9 in a 4.6 arcmin field. Within 30 arcsec there is 1, and 2.0 are expected. Within 60 there are 8, and 7.9 expected. The method is rough (it was checked only on galaxies nearer than redshift 1.5, and it misplaces quasars) and cannot see faint or heavily dusty neighbors. The "Big Wheel" lives in a rich crowd, so this one may have grown big without that help.
- **Nearest known quasar neighbor:** 1.5 arcmin away at redshift 2.464. That is unrelated.
- **Group in front.** DESI shows 24 galaxies at redshift 0.164 within 400 arcsec, moving at about 290 km/s. The nearest is 13 arcsec from the quasar. Together they enlarge the disk by about 5 to 10%, at most 20% if the group is twice as heavy as it looks. No second quasar image is seen.
- **Gas cloud at 2.2739:** magnesium, iron, silicon, carbon and aluminum lines, hydrogen log 20.1. Its silicon line strength suggests about a tenth of the Sun's metal share, good to a factor of 2. Its speeds spread over about 200 km/s. No zinc, chromium or neutral carbon, so it is not a dense cold cloud. A possible second cloud in carbon IV at 2.402 is too weak to trust (2.5 sigma). No bright galaxy with fitting colors sits within 8 arcsec, so the cloud's own galaxy is either small, hidden in the glare, or this disk (`d_gas.py`). No sodium or calcium seen from the nearby group galaxy, but only lines stronger than about 1.5 to 2 angstroms would show.

## 4. Whose disk is it?
| Test | Quasar's galaxy (2.57) | Cloud's galaxy (2.27) |
|---|---|---|
| Colors, chi-square | 1.3 | 4.3 (2 to 5 times less likely) |
| Centered on the quasar within 0.1 arcsec | Expected | About 1 in 7,000 per quasar |
| Disk has about 1.5 magnitudes of dust, quasar has under 0.2 | Needs a clear path out of half the disk | Needs a clear path through all of it |
| Thin gas at 2.27 | Fits a small or far-off galaxy | Too thin for the middle of a dusty disk, unless there is a hole |
| Cloud's metal share, about a tenth of the Sun's | Fits a small galaxy or an outskirt | Low for the middle of a galaxy this heavy |
| No other bright galaxy seen that could own the cloud | Needs a small or hidden one | Explains it |
| Quasar is one clean point, as narrow as five stars in three bands (0.113 to 0.119 against 0.109 to 0.121 arcsec) | Expected | A heavy galaxy lined up this well should split it into two points 0.1 to 0.2 arcsec apart. Not seen, but a lighter or slightly off-center galaxy would not (`e_last.py`) |
| Six clumps, summed chi-square | 31 | 26, slightly better |
| Adding WISE | No preference | No preference |

Nearer than redshift 1.8 fails badly. The quasar's own galaxy is the simpler answer. It is not proven.

## 5. How unusual is it?
- Five quasars at redshift 1.6 to 3.5 seen by Webb sit in disk-like galaxies that are [more compact than normal](https://arxiv.org/abs/2209.03359), and one has a bar. Dusty quasars near 2.4 sit in galaxies with half-light sizes of [1.4 to 2.9 kpc](https://arxiv.org/html/2506.12124v1). This one is 8.5.
- A fainter feeding black hole at redshift 2.09 has a disk of [about 3 kpc with arm-like features](https://arxiv.org/pdf/2408.08492).
- The [Big Wheel](https://arxiv.org/abs/2409.17956) (redshift 3.25) has 9.6 kpc, 280 km/s of spin and an X-ray black hole, but it is not a bright quasar.
- About [8% of galaxies near redshift 2.75](https://arxiv.org/html/2312.12389v2) look spiral in Webb pictures, so early spirals alone are not rare.
- **So:** early giant disks are known, and so are quasars in disks. The check was repeated on 2026-12-14 and found a close cousin, [GWS-CC50](https://arxiv.org/abs/2612.00144), posted 30 November 2026: a barred spiral at redshift 2.91 with a broad-line black hole, 5.2 kpc, and measured spin. This one is wider (8.5 kpc), and it is the widest broad-line host past redshift 2 found in the papers checked, if the disk is at 2.57. It is not the first spiral with an open, feeding black hole that early.

## 6. What a telescope should see
| | If 2.57 | If 2.27 |
|---|---|---|
| Hydrogen-alpha | 2.341 microns | 2.149 microns |
| Oxygen III | 1.786 | 1.640 |
| Carbon monoxide (3-2) | 97.0 GHz | 105.6 GHz |

- Hydrogen-alpha should be 5e-17 to 5e-16 erg/s/cm2 for 50 to 500 suns a year with this dust. An 8 to 10 meter telescope should reach the middle and top of that range in a few hours. The quasar's own line is broad, so the slit should also cross the disk away from the center.
- A turning disk of this weight should spin at roughly 260 to 350 km/s, so one side shifts by 150 to 200 km/s each way. One turn takes about 150 million years.
- ALMA could get a distance and the spin from carbon monoxide.

## 7. Has anyone already taken the needed spectrum?
No public one was found on 2026-12-14. Each archive also returned data for a well-studied control spot, so the searches work.

| Archive | At this object |
|---|---|
| ESO (all telescopes) | Nothing |
| ALMA | Nothing |
| Keck (MOSFIRE, NIRSPEC, OSIRIS, KCWI, DEIMOS, LRIS, ESI) | Nothing. NIRES returned nothing for the control either, so it is untested |
| Canada's archive (CFHT, Subaru, Gemini, Hubble, NOIRLab, VLASS) | Pictures and radio maps only. Five 2010 fiber frames from Kitt Peak cover the area, but nothing ties them to this object |
| Gemini (through Canada's copy of its records) | Nothing. The control spot returns 121 spectrum files. How recent the copy is could not be read, and Gemini's own site needs a login |
| Webb and Hubble (MAST) | Nothing |

## 8. What is still unknown
Items 1 to 3 need a new observation. Public data cannot answer them.
1. The disk's own distance.
2. Whether it turns.
3. The true star birth rate and the cold gas.
4. Why the quasar's light swings.
5. What sits in the central 3 kpc.
6. Whether the disk was recently disturbed.

## Corrections made here
- **Brightness scale.** Roman's listed values are too low in this field: 0.71 to 0.76 of the true value, from 22 or more stars per band. Earlier numbers on the main page used them as they were. Colors barely change.
- **Star weight:** 1.3e11 is replaced by 2.1e11.
- **When it brightened:** the first version of this study said between 2003 and 2015. The 2008 pictures show it was already bright then.
- **Figures:** the two older figures were redrawn with corrected brightness.
- **Size rank:** largest 4% becomes about 7%, because the galaxy is heavier than thought.

## Paper
The paper source is in `paper/` and on [Zenodo](https://doi.org/10.5281/zenodo.25219910). Not submitted to a journal.

## Scripts
`code/`, run in the order `a_*`, `b_*`, `c_*`, `d_*`, `e_last.py`, `f_*`. They expect a working folder set by the IXION_WORK environment variable. `c_scale.py` measures the brightness scale in any field, `c_hood2.py` the surroundings, `c_lens.py` the group in front, `c_sdss.py` the 2003 check, `c_sed.py` the star weight, `c_redo.py` and `c_redo6.py` the other finds. FSPS must have built the star grid first (`scripts/study30/sps30.py`).
