# Sources

MIMIC-IV v3.1 and eICU-CRD v2.0 require separate authorized access.
The two DuckDB SQL files come from MIT-LCP/mimic-code. See vendor/sql_origins.json
and vendor/MIT-LCP-LICENSE.txt for the pinned sources and license.

External mapping: https://github.com/MIT-LCP/mimic-code/blob/9d2d4dc6cbd40cf353de6e4dee6dfaae084b31a8/mimic-iv/mapping/outputevents_to_loinc.csv
The mapping is excluded. The historical definition uses LOINC 9149-6 (Fluid output gastric tube)
and OMOP 3023454. Terminology rights remain with their respective owners.
This material contains content from LOINC (http://loinc.org). LOINC is copyright © Regenstrief Institute, Inc. and the Logical Observation Identifiers Names and Codes (LOINC) Committee and is available at no cost under the license at http://loinc.org/license. LOINC® is a registered United States trademark of Regenstrief Institute, Inc.

(c) The OMOP Standardized Vocabularies Copyright Observational Health Data Sciences and Informatics, Columbia University, New York, NY. See https://terminology.hl7.org/7.5.0/en/ECS_MR-OMOP.html. A copy of Apache-2.0 is included in vendor/Apache-2.0.txt for OHDSI-origin material, as applicable. Independent source terminologies keep their own rights and conditions. We ship no OMOP vocabulary release or concept table.
