# MaizeSiteTrace V3.3

## Transcript-level prioritization of microRNA target sites in maize

![Version](https://img.shields.io/badge/Version-3.3-blue)
![Python](https://img.shields.io/badge/Language-Python-blue)
![Docker](https://img.shields.io/badge/Deployment-Docker-2496ED)
![Species](https://img.shields.io/badge/Species-Zea%20mays-green)
![License](https://img.shields.io/badge/License-Software%20Use%20Only-orange)
![Research](https://img.shields.io/badge/Field-Bioinformatics-purple)

---

## Developer and Scientific Profile

**Ing. Luigi Cocozza**

Electronic Engineer | Machine Learning Engineer

CREA - Research Centre for Genomics and Bioinformatics

Fiorenzuola d'Arda, Italy

- [GitHub Profile - Luigi Cocozza](https://github.com/luigicocozza)
- [ORCID - Luigi Cocozza](https://orcid.org/0009-0004-5698-0287)

---

## Scientific Overview

MaizeSiteTrace V3.3 is a computational software system
for transcript-level prioritization of candidate microRNA
target sites in maize (Zea mays).

The software supports computational investigation of
microRNA-target interactions and candidate target-site
prioritization in plant genomics and bioinformatics.

MaizeSiteTrace V3.3 was developed by Luigi Cocozza
as a scientific research software project.

## Research Objectives

- Support computational analysis of maize microRNAs.
- Identify and prioritize candidate microRNA target sites.
- Support transcript-level investigation of target interactions.
- Facilitate reproducible computational analyses.
- Provide accessible graphical interfaces for researchers.
- Support candidate selection for further biological investigation.

Computational predictions and prioritization results
should not be interpreted as definitive experimental
confirmation of biological interactions.

## Reference Genome

The software package manifest identifies the following
maize reference resources:

- Species: Zea mays
- Reference assembly: Zm-B73-REFERENCE-NAM-5.0
- Reference transcript sequences: cDNA FASTA
- Transcript-to-gene mapping: TSV

Reference files identified in the package manifest:

- Zea_mays.Zm-B73-REFERENCE-NAM-5.0.cdna.all.fa.gz
- Zea_mays.Zm-B73-REFERENCE-NAM-5.0.tx2gene.tsv

## Software Architecture

The Windows distribution integrates two graphical
user interfaces and an API within a Docker-based
execution environment.

| Component | Technology or Interface |
|---|---|
| Programming language | Python |
| Graphical user interfaces | Streamlit |
| Deployment | Docker |
| Distribution platform | Windows x64 |
| Container environment | Linux |
| Main graphical interface | V3.2 |
| Target prediction interface | V3.3 |
| Reference genome | Maize B73 NAM 5.0 |

## Graphical User Interfaces

When the complete Windows distribution is running,
the documented local interfaces are:

| Interface | Local address |
|---|---|
| Main GUI V3.2 | http://127.0.0.1:8503 |
| Target Prediction GUI V3.3 | http://127.0.0.1:8502 |
| API documentation | http://127.0.0.1:8000/docs |

## Installation and Execution

The original Windows distribution requires Docker Desktop
running in Linux container mode.

1. Obtain the complete authorized Windows distribution.
2. Extract the entire distribution archive.
3. Start Docker Desktop in Linux container mode.
4. Execute START.bat.
5. Access the graphical interfaces in the web browser.
6. Execute STOP.bat to stop the services.

External LLM servers and associated models, where used,
remain separate services.

The GitHub repository should not be assumed to contain
all components of the complete distribution archive.

See the original [README.txt](README.txt) for the
distribution instructions.

## Reproducibility and Package Integrity

The original software manifest records SHA-256 identifiers
for Docker images and selected software and reference files.

See [MANIFEST.json](MANIFEST.json) for the recorded
integrity information.

## Scientific Publication

The scientific methodology and evaluation of the software
are described in the following preprint:

**MaizeSiteTrace V3.3 for transcript-level prioritization
of microRNA target sites in maize**

Author: Luigi Cocozza

Repository: bioRxiv

Year: 2026

DOI: [10.64898/2026.12.03.771111](https://doi.org/10.64898/2026.12.03.771111)

Publication status: Scientific preprint.

The preprint should not be described as a peer-reviewed
journal publication unless its publication status changes.

## How to Cite

Cocozza, L. (2026).
MaizeSiteTrace V3.3 for transcript-level prioritization
of microRNA target sites in maize.
bioRxiv.
https://doi.org/10.64898/2026.12.03.771111

## License and Terms of Use

MaizeSiteTrace V3.3 is distributed under the
Software Use Only License.

Public repository visibility does not imply
an open-source software license.

The license grants specified rights to download,
install and run the lawfully obtained software
for the user's own use.

Modification, adaptation, derivative versions,
redistribution, republication, sale and sublicensing
require prior written permission from the relevant
rights holders, except as permitted by applicable law.

Third-party software, dependencies and data remain
subject to their respective license terms.

The complete license is available in
[LICENSE.txt](LICENSE.txt), which governs the terms of use.

## Author and Scientific Identity

**Ing. Luigi Cocozza**

Electronic Engineer | Machine Learning Engineer

CREA - Research Centre for Genomics and Bioinformatics

- ORCID: https://orcid.org/0009-0004-5698-0287
- GitHub: https://github.com/luigicocozza

Research interests:

- Artificial Intelligence
- Machine Learning
- Plant Genomics
- Bioinformatics
- MicroRNA Target Prediction
- Computational Biology
- Precision Agriculture

---

MaizeSiteTrace V3.3 | Luigi Cocozza | 2026

## Official Software Archive and Persistent DOI

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24278931.svg)](https://doi.org/10.5281/zenodo.24278931)

MaizeSiteTrace V3.3 is archived on Zenodo.

- Author: Luigi Cocozza
- Software version: 3.3
- Publication date: November 17, 2026
- Version DOI: https://doi.org/10.5281/zenodo.24278931
- All versions DOI: https://doi.org/10.5281/zenodo.24278930
- Official archive: https://zenodo.org/records/24278931
- Associated preprint: https://doi.org/10.64898/2026.12.03.771111

The archived software remains subject to its original
Software Use Only License.
