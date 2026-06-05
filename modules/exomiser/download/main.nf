/*

Copyright (c) 2026 Pierre Lindenbaum

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
The MIT License (MIT)
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

*/

/**
*hg38.zip

  Length      Date    Time    Name
---------  ---------- -----   ----
        0  06-13-2024 13:57   2406_hg38/
112848896  06-13-2024 13:57   2406_hg38/2406_hg38_clinvar.mv.db
 63603532  06-10-2024 16:46   2406_hg38/2406_hg38_transcripts_refseq.ser
451391488  06-10-2024 16:46   2406_hg38/2406_hg38_genome.mv.db
 24070733  06-10-2024 16:46   2406_hg38/2406_hg38_transcripts_ensembl.ser
 77506961  06-10-2024 16:46   2406_hg38/2406_hg38_transcripts_ucsc.ser
31914225664  06-10-2024 16:47   2406_hg38/2406_hg38_variants.mv.db
      626  06-13-2024 16:47   2406_hg38.sha256


*_phenotype
  Length      Date    Time    Name
---------  ---------- -----   ----
        0  06-18-2024 15:45   2406_phenotype/
9290592256  06-18-2024 15:45   2406_phenotype/2406_phenotype.mv.db
 10155910  06-18-2024 15:45   2406_phenotype/hp.obo
740933632  06-18-2024 15:45   2406_phenotype/rw_string_10.mv
        0  06-18-2024 15:45   2406_phenotype/phenix/
        0  06-18-2024 15:45   2406_phenotype/phenix/out/
 99936475  06-18-2024 15:45   2406_phenotype/phenix/out/4.out
 77840455  06-18-2024 15:45   2406_phenotype/phenix/out/10.out
 59348516  06-18-2024 15:45   2406_phenotype/phenix/out/20.out
 62419063  06-18-2024 15:45   2406_phenotype/phenix/out/17_symmetric.out
 71827504  06-18-2024 15:45   2406_phenotype/phenix/out/3_symmetric.out
 66716000  06-18-2024 15:45   2406_phenotype/phenix/out/15.out

  Length      Date    Time    Name
---------  ---------- -----   ----
        0  02-29-2024 13:51   exomiser-cli-14.0.0/
        0  02-29-2024 13:51   exomiser-cli-14.0.0/examples/
        0  02-29-2024 13:51   exomiser-cli-14.0.0/lib/
    20082  02-29-2024 13:49   exomiser-cli-14.0.0/CHANGELOG.md
     4771  02-29-2024 13:51   exomiser-cli-14.0.0/application.properties
     5302  02-29-2024 13:51   exomiser-cli-14.0.0/examples/NA19722_601952_AUTOSOMAL_RECESSIVE_POMP_13_29233225_5UTR_38.yml
      548  02-29-2024 13:51   exomiser-cli-14.0.0/examples/output-options.yml
     1906  02-29-2024 13:51   exomiser-cli-14.0.0/examples/preset-genome-analysis.yml
      287  02-29-2024 13:51   exomiser-cli-14.0.0/examples/test-analysis-batch.txt
     5277  02-29-2024 13:51   exomiser-cli-14.0.0/examples/test-analysis-genome.yml
     3402  02-29-2024 13:51   exomiser-cli-14.0.0/examples/exome-analysis.yml
     1492  02-29-2024 13:51   exomiser-cli-14.0.0/examples/pfeiffer-family.yml
      556  02-29-2024 13:51   exomiser-cli-14.0.0/examples/pfeiffer-output-options.yml
      950  02-29-2024 13:51   exomiser-cli-14.0.0/examples/pfeiffer-phenopacket.yml
  8258566  02-29-2024 13:51   exomiser-cli-14.0.0/examples/NA19722_252900_AR_SGSH_1_NONSYNONYMOUS.vcf

*/
process DOWNLOAD_EXOMISER {
tag "${meta.id}"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta ),path(dict)
output:
    tuple val(meta),path("exomiser-cli"),emit:exomiser
	path("versions.yml"),emit:versions
script:
    def base=task.ext.base?:"https://data.monarchinitiative.org/exomiser/latest/"
"""
mkdir -p TMP
set -x 

curl -o TMP/jeter.html "${base}"

tr "<> \\"" "\\n"  < TMP/jeter.html | grep ^http | grep 'distribution.zip\$' > TMP/jeter1.url
test -s TMP/jeter1.url
curl -L -o TMP/jeter.zip \$(cat TMP/jeter1.url)
(cd TMP && unzip jeter.zip)
mv -v TMP/exomiser-cli-* TMP/exomiser-cli
mkdir -p TMP/exomiser-cli/data

tr "<> \\"" "\\n"  < TMP/jeter.html | grep ^http | grep '_${meta.ucsc_name}.zip\$' > TMP/jeter1.url
test -s TMP/jeter1.url
curl -L -o TMP/jeter.zip \$(cat TMP/jeter1.url)
unzip TMP/jeter.zip -d TMP/exomiser-cli/data/


tr "<> \\"" "\\n"  < TMP/jeter.html | grep ^http | grep '_phenotype.zip\$' > TMP/jeter1.url
test -s TMP/jeter1.url
curl -L -o TMP/jeter.zip \$(cat TMP/jeter1.url)
unzip TMP/jeter.zip -d TMP/exomiser-cli/data/

mv -v TMP/exomiser-cli ./

cat << EOF > versions.yml
${task.process}:
    curl: \$(curl --version 2>&1 | head -n1)
EOF
"""
stub:
"""
mkdir exomiser-cli-14.0.0
touch versions.yml
"""
}
