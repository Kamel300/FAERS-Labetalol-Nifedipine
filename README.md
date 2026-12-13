# Labetalol and nifedipine in FDA adverse event reports, 2004–2026

R and Python code for a FAERS disproportionality analysis of preterm delivery, pregnancy loss and neonatal events reported with labetalol and nifedipine, January 2004–September 2026.

**Study authors**  Ahmed Mostafa Ahmed Kamel and Sayed F. AbdelWahab

The study compares the odds that a report mentions a particular outcome when it lists labetalol alone or nifedipine alone among the two study drugs. Other medicines may also appear. The analysis distinguishes preterm delivery from infant prematurity and examines pregnancy reports in which the study drug had a linked hypertensive indication.

## Data source and interpretation

The U.S. Food and Drug Administration (FDA) publishes the [quarterly data extracts](https://www.fda.gov/drugs/fda-adverse-event-monitoring-system-aems/fda-adverse-event-monitoring-system-aems-latest-quarterly-data-files) for the historical Adverse Event Reporting System (AERS) and FDA Adverse Event Reporting System (FAERS) through the FDA Adverse Event Monitoring System (AEMS) archive. This independent analysis reflects the authors’ interpretation. Attribution to FDA does not imply endorsement.

- A report describes a suspected event. It does not establish causation or constitute an admission of responsibility. Reports may be incomplete, unverified, duplicated, corrected, merged or withdrawn.
- The unit of analysis is a distinct FDA case identifier. Several reports can concern the same person. Reporting patterns may reflect the indication, other treatments and which events get reported.
- The extracts lack a denominator of all exposed pregnancies. Reporting odds cannot establish incidence, comparative clinical risk or which medicine to prescribe. See [FDA’s explanation of reporting limitations](https://www.fda.gov/drugs/fdas-adverse-event-reporting-system-faers/fda-adverse-event-reporting-system-faers-public-dashboard).

## Sharing and licensing

This repository distributes analysis code and documentation. Download source data from FDA and review the notices accompanying each release. Keep individual records and linkage files local. Do not attempt to identify patients or reporters. Submit only synthetic examples in issues and pull requests. Review aggregate results for disclosure risk before sharing.

The [MIT license](LICENSE) covers the authors’ original software. It grants no rights to FDA data, third-party dictionaries, terminology, trademarks, or documents. See [FDA website policies](https://www.fda.gov/about-fda/about-website/website-policies). Access to DrugBank, Micromedex, Martindale, Index Nominum and other third-party resources remains subject to their respective terms. No source monographs or complete terminology files are included.

MedDRA® is a medical terminology developed under the auspices of the International Council for Harmonisation of Technical Requirements for Pharmaceuticals for Human Use (ICH). MedDRA® trademark is registered by ICH. See the [MedDRA data sharing guidance](https://files.meddra.org/www/Website%20Files/Welcome%20Pages/000198%20Statement%20on%20MedDRA%20Data%20Sharing_5.pdf).

## Inputs

Use R 4.4.2 with data.table 1.18.2.1 (see work/pregnancy_submission/renv.lock), Python 3 and ripgrep on PATH. Use a fresh working copy. Paths below start at the repository root.

Download the [FDA quarterly ASCII releases](https://fis.fda.gov/extensions/fpd-qde-faers/fpd-qde-faers.html) from 2004 Q1 through 2026 Q3, including DEMO, DRUG, INDI, REAC, OUTC, available RPSR files and deletion lists. Keep older AERS versions where available. Releases or historical corrections can change results. The study also requires the drug dictionary and adjudicated variants described in manuscript Online Resources 5 and 6. They are not hosted here. Contact the authors about access if the supplement is unavailable. Preserve the original CSV column names. This repository deliberately omits licensed source documents, raw data, intermediate records and case identifiers.

## Execution order

1. Set FAERS_STUDY_ROOT to the absolute path of work/pregnancy_submission. Use FAERS_RAW_DIR for the annual raw folders and FAERS_SUPPLEMENTAL_DIR for supplemental FDA files. Set FAERS_DRUG_DICTIONARY and FAERS_REVIEWED_DRUG_VARIANTS to the absolute paths of ESM_5.csv and ESM_6.csv. The analysis scripts below are relative to FAERS_STUDY_ROOT unless specified.
2. Run 01_data_cleaning.R in baseline mode with FAERS_RUN_DIR set to a fresh baseline folder and FAERS_EXPANDED_CONTEXT unset. Set FAERS_BASELINE_RECORDS to the resulting data/processed/Pregnancy_Analysis_Records.rds. The subsequent analyses load functions in 02_analysis.R.
3. Use follow_up/expanded_maternal_infant as the expanded run folder. Set FAERS_RUN_DIR to its absolute path, FAERS_EXPANDED_CONTEXT=1, FAERS_RETAIN_CHECKPOINT=1 and FAERS_EXPANDED_RULES to the full path of follow_up/expanded_term_rules.R. Run 01_data_cleaning.R again and then follow_up/summarize_expanded_extraction.R. Check the broad cohort against Table S2 before proceeding.
4. Create review_audit under the expanded folder. Set FAERS_REVIEW_AUDIT_TASK=census, FAERS_PREGNANCY_STAGE_DIR to the expanded checkpoint folder and FAERS_REVIEW_CENSUS to review_audit/Source_Census.csv (absolute paths). Rerun 01_data_cleaning.R. For the dates audit, set FAERS_REVIEW_AUDIT_TASK=dates, FAERS_REVIEW_COHORT to data/processed/Expanded_Maternal_Infant_Records.rds under the expanded folder and FAERS_RUN_DIR to review_audit/dates. Rerun 01_data_cleaning.R. Clear the audit and checkpoint settings and restore FAERS_RUN_DIR to the expanded folder.
5. Run scripts 05, 07, 08 and 10–13 in the expanded folder, in order. Script 12 takes the expanded folder, raw directory and supplemental directory as arguments. For the optional figure scripts check their commandArgs statements before running.
6. From the repository root create outputs/Drug_Safety_Revised, outputs/Referee_revision and outputs/Clinical. Run scripts 15–18 in the expanded folder, then work/19_age.R through work/22_figure.R. Script 16 uses the two raw-directory environment variables. Source data were incomplete. Check source coverage against Table S10.

## Interpretation and validation

The broad cohort contains 6,822 records. The post hoc primary comparison contains 4,891 records listing one study drug. The pregnancy subset contains 4,621 records and its linked hypertension subgroup contains 1,898. Historical script labels referring to independent entry describe the narrower criteria, which can still depend on reporting of exposure. Verify the data release and report filters if these checks fail. This is an archive of the analysis scripts, not a self-contained data package. The published script layout has not been rerun from scratch in a clean environment.

## Additional checks

Scripts 16 and 17 use the checked source extraction, including legacy file names with the _new suffix removed when locating RPSR files. The final source and cluster results are written to outputs/Referee_revision. Use the profile intervals from script 15 and the source model from script 17 for Table S10. The initial Wald approximation in script 13 is not the reported adjusted interval. After script 17, run work/23_tipping_point.py to reconstruct Table S13 from the documented cell counts. The comparison removes hypothetical reports; no individual report was assigned a hidden indication.
