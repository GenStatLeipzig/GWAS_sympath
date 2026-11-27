# GWAS of community-acquired pneumonia (CAP) susceptibility and severity in the SYMPATH project

This repository contains analysis code used for the GWAS of CAP severity and susceptibility.

> [!NOTE]
> The in-house annotation pipeline used for harmonization and credible set annotation will  will not be provided.
> The following annotation steps are therefore not covered in this repositiory:
> - Functional variant annotation by Ensembl
> - Annotation with CADD score
> - Annotation with previously reported variants in the GWAS catalogue
> - Cis- and trans-eQTL annotation based on GTEx and custom eQTL references

## General information

All scripts are included in the 00_scripts folder. Results are written into appropriate folder at the projectpath level.

**00_source.R:** Includes project parameters (file paths, quality control parameters, libraries, and helper functions).

**_main.R:** Includes the list of analysis scripts in order of execution.

**_data/:** Contains list of literature variants and a list of cytokine genes used by some of the annotation scripts.

**01_sumstats/:** Folder to deposit the summary statistics in. An example for the expected naming of columns is given in this folder. Files should be named in the following pattern: GWAS_*phenotype*-*date*.tsv.gz

## Overview of analysis steps

**Step 02:** Quality control and plotting

**Step 03:** Locus definition

**Step 04:** Regional association plots

**Step 05:** Colocalization of traits at genome-wide significant loci with multiple associations

**Step 06:** Conditional and joint analysis

**Step 07:** Credible set definition with SuSiE. Pipeline for bioinformatic annotation of the variants included in the credible sets is not provided in this repository.

**Step 08:** Heritability estimation by LD-score regression

**Step 09:** Colocalization with GTEx eQTLs

**Step 10:** Lookup of literature variants

**Step 11:** Creation of Figure for associations across traits

**Step 12:** Lookup of cytokine genes

**Step 13:** Association of imputed HLA alleles

**Step 14:** Power analysis

**Step 15:** PCA comparision with 1000Genomes

**Step 16:** MAMBA and roboustness

## Disclaimer

THE SOFTWARE AND THE DATA IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
