# Quasar in a Giant Disk candidate, J155817.9+061502

Name: **Ixion Galaxy**, short **Ixion J1558+0615** (named on 2026-12-14). No galaxy had this name; the only object called Ixion is a body beyond Neptune.

Found 2026-12-14 in public Roman pictures, in round four (quasars that already have a public DESI spectrum). RA 239.574758, Dec +6.250624. The position is public since the [Zenodo preprint](https://doi.org/10.5281/zenodo.25219910) of 2026-12-14.

![Roman color, the disk with the quasar removed, the two brightness curves, and the DESI spectrum](../figures/giant-disk-quasar.png)

**Read next:** [the full study](giant-disk-full-study.md) has the corrected numbers, the brightness history and the surroundings.

## What it looks like
A bright quasar, which is a giant black hole feeding hard, sits in the middle of a huge red disk with arms and clumps. The disk is about 30 kpc (100,000 light years) across, as wide as the Milky Way, at a time when the universe was only about 2.6 billion years old. It is about twice as wide as the usual galaxy of its weight then. The "Big Wheel" galaxy that made news in 2025 is the same kind of giant (30 kpc, half-light radius 9.6 kpc, redshift 3.25), but its neighbor quasar lives in another galaxy.

## What is confirmed
- **The black hole and its distance.** The DESI DR1 spectrum shows broad hydrogen, carbon IV and carbon III] lines at redshift 2.5665. The carbon IV line is 7,000 km/s wide, which gives a black hole of roughly a billion suns (log 9.0 +- 0.4).
- **The disk is real.** It shows in all six Roman bands after the quasar is subtracted. Three bare stars of similar brightness leave 0.06 to 0.34 microjansky in the ring where this one leaves 7.7 (F158) and 9.4 (F184), all on Roman's uncorrected scale (`size30.py`).
- **Directions and position** were checked on two Gaia stars, to 0.1 arcsec (`northcheck.py`).

## What was measured
Brightness was corrected on 2026-12-14 with stars in the same pictures. Roman's listed values are 24 to 29% too low here. The side next to the streaks is left out of the ring, so these are not the old values times one factor. Total disk light is in the full study.

| Band | Quasar (microjansky) | Disk, 0.5 to 1.9 arcsec ring without the streak side |
|---|---|---|
| F062 | 4.88 | 1.71 +- 0.16 |
| F087 | 5.12 | 2.69 +- 0.27 |
| F106 | 6.78 | 3.73 +- 0.24 |
| F129 | 5.90 | 6.53 +- 0.28 |
| F158 | 5.68 | 10.99 +- 0.33 |
| F184 | 6.04 | 13.98 +- 0.36 |

- **Size:** half the disk light is inside 1.05 arcsec (8.6 kpc) and 90% inside 1.85 arcsec (15 kpc). F184 gives 8.4 and 15 kpc.
- **Center:** the disk and the quasar line up within about 0.1 arcsec.
- **Stars:** about 2.1e11 suns (1.6 to 2.8e11), from the full study. This replaces 1.3e11, which used Roman's uncorrected brightness.
- **A gas cloud in front:** the spectrum also holds sharp dark lines of magnesium, iron, silicon, aluminum and carbon at redshift 2.2739. Score 13.3, the best false match scores 4.0 (`abs30.py`). Iron this strong next to magnesium usually means a thick cloud of a galaxy.
- **How rare:** ring light was measured around 420 well-detected quasars at redshift 1.8 to 3.5 on public Roman pictures. This one has the second highest share of light around it. The highest (mq 769) is a chain of separate galaxies, not a disk (`rankc.py`).

## Why the disk most likely holds the quasar
1. **Center.** A galaxy this bright falls within 0.13 arcsec of a given quasar about once in 7,000 tries (1.4e-4). Hundreds of quasars were viewed, so luck is about a 5% effect at most before the points below.
2. **Color.** A star model with ages limited by the age of the universe fits redshift 2.57 (chi-square 1.3) and 2.27 (4.3), and fails for anything nearer than 1.8 (about 22 or more). With looser 8% errors the order is the same (0.6, 1.9, 10 or more).
3. **No dust in front.** A nearby dusty disk could copy the color, but it would also redden the quasar. The quasar allows at most about 0.2 magnitudes of dust in front.
4. **No other gas in front.** No believable magnesium absorption between redshift 0.5 and 2.49 except the cloud at 2.274. A big disk right in front should show some.
5. **The cloud in front is thin.** Its hydrogen line at 3980 angstrom gives log N = 20.1 (19.7 to 20.4). Planted clouds of 19.5 to 22 are recovered to 0.1 to 0.2 (`dla30.py`). Clouds this thin usually sit in the outskirts of a galaxy, 10 kpc or more from the center. Light through the middle of a giant young disk should normally meet far more gas and dust. This is support, not proof, because some old disks have little gas in the center.

## Not proven
1. **The disk's own distance.** No spectrum of the disk exists. The early template fit that also allowed redshift 0.5 to 1.2 is replaced by the star model above.
2. **The disk could be the galaxy that owns the gas cloud, at redshift 2.274.** Its color fits a little worse there: about 2 to 5 times less likely. That is not enough to decide. The thin gas cloud argues against this. If true, a quasar is shining straight through the middle of a giant early disk, which would be just as rare. One spectrum of the disk decides it: hydrogen-alpha falls at 2.34 microns for the quasar's galaxy and 2.15 microns for the cloud.
3. **That it turns.** Arms and a flat shape suggest a rotating disk. Only a spectrum across it can show that. A collision remnant is possible.
4. **The thin streaks to the southeast.** The brighter one has the colors of a separate galaxy near redshift 0.8. They are probably not part of the disk.
5. Each band has only one or two exposures. Six bands agree.

## Deeper study (2026-12-14)
![Winding arms, light profile, and distance from color](../figures/giant-disk-study.png)

- **Is it a galaxy?** Yes on present evidence: extended starlight in six bands that fades outward like a disk (scale length 4.7 kpc, seen out to about 18 kpc), with arms and clumps.
- **Two-armed pattern:** the angle of the two-fold light pattern turns steadily from about 0 to 75 degrees between 4.5 and 14 kpc. F158 and F184 show it separately, at 3 to 8 times the blank-sky level. F129 agrees more weakly. A warped or disturbed disk can also make such a turn. The disk is lopsided too, which hints at a recent disturbance.
- **Tilt:** axis ratio 0.80 to 0.85, so it is seen about 35 degrees from face-on.
- **Size for its weight:** half-light radius 8.5 kpc against about 4.4 kpc for normal star-forming galaxies of this mass then (van der Wel et al. 2014, Table 1, scatter 0.19 in log). That is about 1.5 sigma, the largest 7% or so. Large, but not impossible on its own. What is unusual is the combination with a bright quasar.
- **Dust and star birth:** the colors want about 1.8 magnitudes of dust and fast star birth, hundreds of suns a year or more. Colors alone measure this poorly.
- **Dust argument:** a disk that dusty in front of the quasar should redden it, and the quasar is not reddened. A gap in the dust could still let it through.
- **Surroundings:** no other galaxy with the same color jump within 16 arcsec (130 kpc). One within 20 arcsec, 4 of 63 in the field. No sign of a crowd, unlike the Big Wheel. One small field cannot rule out a loose group.
- **Radio:** no clear source. LoTSS 0.34 mJy at the spot with noise 0.13 (2.6 sigma). Nothing in three VLASS passes (noise 0.13 to 0.17 mJy). This is not a strong jet galaxy.
- **Scripts:** `scripts/study30/` (`study30.py`, `arms30.py`, `sps30.py`, `fig30b.py`). `sps30.py` needs the FSPS star library to build its grid. In `study30.py` the template masses are not age-limited, so they are too high and not used.

## Earlier reports
Checked 2026-12-14:
- **VizieR mirror, every table, 5 arcsec:** survey rows only (AllWISE, Pan-STARRS, SDSS, Legacy Surveys, DESI DR1). Older surveys list it as a plain point.
- **SIMBAD:** nothing within 12 arcsec. The control query on the Infinity Galaxy returns its entry.
- **Milliquas, RACS, NVSS, ROSAT, eROSITA:** nothing.
- **Archives:** no Hubble, Webb, or Roman spectral frames, and nothing at ESO, ALMA, Keck or Gemini (Canada's copy of its records).
- **NED:** one bare infrared row, WISEA J155817.92+061502.1, with no object type and no redshift. First found through its name service, then confirmed by its position search when that came back the same day. No papers are linked.
- **Papers:** a web search by its name found nothing. No paper on a Roman quasar host was found.

Closest published galaxy: GWS-CC50 (arXiv 2612.00144, 30 November 2026), a barred spiral at redshift 2.91 with a broad-line black hole and a 5.2 kpc half-light radius. Also: five quasars at redshift 1.6 to 3.5 seen by Webb (arXiv 2209.03359) have hosts more compact than normal galaxies, the opposite of this one.

**Privacy slip:** one web search used the object's position-based name, so a search engine received the position. Nothing about the disk was sent with it. Do not repeat this.

## Next step
