# Public-release checklist

- [x] Run `scripts/00_collect_original_scripts.sh /data/poultry_metagenome`
- [x] Confirm SHA-256 checksums for all original scripts
- [x] Inspect scripts for passwords, access tokens and confidential information
- [x] Remove or anonymize farm-identifying details not intended for publication
- [x] Confirm commercial housing terminology is "commercial housed-layer" rather than "caged" where describing this study
- [x] Record exact software versions not already captured in the thesis
- [x] Record exact ResFinder, VFDB, PlasmidFinder, dbCAN and HUMAnN database releases/commits
- [x] Add raw-read SRA/ENA accession
- [x] Add compact source data for each main figure/table
- [x] Add final GitHub URL to `CITATION.cff`
- [x] Tag `v1.0.0`
- [x] Create a Zenodo archive and DOI
- [ ] Add GitHub and Zenodo links to the thesis/manuscript
