# HD 147438: Mass-Gap Companion Candidate

Publication-ready analysis package for **HD 147438** (Gaia DR3 5933586075026511744),
an SB1 binary with a probable compact companion in the 2–5 M☉ mass gap.

## Key Results

| Parameter | Value |
|-----------|-------|
| Spectral type | G5/8 II/III |
| Period | 483.6 d |
| Eccentricity | 0.469 |
| K₁ | 23.6 km/s |
| f(M) | 0.457 M☉ |
| M₁ (adopted) | 5.0 ± 1.5 M☉ |
| M₂,min | 3.1 M☉ |
| M₂ (median) | 3.9 M☉ |
| P(M₂ > 3 M☉) | 82.5% |
| P(mass gap) | 51.8% |
| P(BH > 5 M☉) | 30.7% |
| Companion exclusion | 23× |

## Repository Structure

```
paper/              LaTeX manuscript and cover letter
  figures/          Publication figures (6 PDFs)
  manuscript.tex    MNRAS-format paper
  cover_letter.tex  Submission cover letter
  references.bib    BibTeX references
scripts/            Reproducible analysis pipeline
  02–07             Six analysis scripts
results/            JSON output from each script
```

## Reproducing the Analysis

```bash
pip install -r requirements.txt
cd scripts
python 02_fit_sed_extinction.py
python 03_compute_mass_posterior.py
python 04_companion_exclusion.py
python 05_alternative_scenarios.py
python 06_make_figures.py
python 07_sensitivity_analysis.py
```

## Author

Joel Ayala-Baez (jayalabaez@gmail.com) — Independent Researcher

## License

MIT License. See [LICENSE](LICENSE).
