# Public-release checklist

- [ ] Run `scripts/00_collect_original_scripts.sh /data/poultry_metagenome`
- [ ] Confirm SHA-256 checksums for all original scripts
- [ ] Inspect scripts for passwords, access tokens and confidential information
- [ ] Remove or anonymize farm-identifying details not intended for publication
- [ ] Confirm commercial housing terminology is "commercial housed-layer" rather than "caged" where describing this study
- [ ] Record exact software versions not already captured in the thesis
- [ ] Record exact ResFinder, VFDB, PlasmidFinder, dbCAN and HUMAnN database releases/commits
- [ ] Add raw-read SRA/ENA accession
- [ ] Add compact source data for each main figure/table
- [ ] Add final GitHub URL to `CITATION.cff`
- [ ] Tag `v1.0.0`
- [ ] Create a Zenodo archive and DOI
- [ ] Add GitHub and Zenodo links to the thesis/manuscript
