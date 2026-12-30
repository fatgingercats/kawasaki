# Milestone 0–1 handoff

This file records accessibility only. It does not claim causal findings.

| module | data need | status | ready | blocking issue |
|---|---|---|---|---|
| M1 | KD GWAS study metadata | direct_api | yes_for_inventory |  |
| M1 | KD GWAS full summary statistics for MR | partial | partial | OpenGWAS JWT missing |
| M1 | exposure GWAS / pQTL / eQTL inventory | direct_api_for_catalog_traits | yes_for_inventory | UKB-PPP/eQTLGen file access still portal-specific |
| M1 | R MR packages | tools_missing | no_until_packages_installed | TwoSampleMR,coloc,dlnm,Epi,MendelianRandomization,ieugwasr,yaml,testthat |
| M2 | Japan weekly pathogen panel | direct_http | yes_for_pathogen_exposures |  |
| M2 | Japan weekly prefecture KD outcome | not_in_idwr_sample | no_for_weekly_kd_panel | public weekly prefecture KD series not identified in sampled official IDWR files |
| M2 | prefecture child population denominators | portal_ok_api_blocked | partial | ESTAT_APP_ID missing |
| M3 | KD GEO series metadata | direct_api | yes_for_metadata_audit |  |
| M3 | MIS-C GEO series metadata | direct_api | yes_for_metadata_audit | query may include non-MIS-C hits; Milestone 3A must curate |
| M3 | raw FASTQ pathogen scan | metadata_only | no_fastq_deferred | sra-tools/kraken2/STAR missing; large FASTQ download out of scope for M1 |
| M4 | Japan long-run KD survey tables | direct_http_pdf | yes_for_pdf_extraction_with_audit | numeric extraction must preserve table provenance; figure-only series stay empty |
| M4 | Japan births / parity / maternal age | portal_ok | partial | ESTAT_APP_ID missing for automated table pull |
| M4 | Round-1 Hawaii / NZ / US / Japan comparison tables | local_tables_present | yes_as_prior_observations_with_reverification |  |

## Supplemental live notes

- GEO KD query returned 110 GSE records; 35 titles contain Kawasaki/MCLS terms.
- JIHS provisional IDWR indexes were available for 2023-2026; 2015-2022 provisional indexes returned 404. Legacy NIID pages at idsc.niid.go.jp remained reachable.
- GWAS Catalog disease_trait searches for MIS-C, IgA vasculitis, vitamin D and coronary artery aneurysm returned 0; Henoch-Schoenlein purpura efo_trait retry returned 7.
- No FASTQ files were downloaded.
