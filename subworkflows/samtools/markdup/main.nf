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
include { SAMTOOLS_COLLATE                         } from '../../../modules/samtools/collate'
include { SAMTOOLS_FIXMATE                         } from '../../../modules/samtools/fixmate'
include { SAMTOOLS_SORT                            } from '../../../modules/samtools/sort'
include { SAMTOOLS_MARKDUP                         } from '../../../modules/samtools/markdup'

workflow SAMTOOLS_MARKDUPLICATES {
take:
    _metadata
    fasta
    fai
    bams_ch
main:
    versions = channel.empty()
    multiqc = channel.empty()

    SAMTOOLS_COLLATE(
                fasta,
                fai,
                bams_ch
                )
        versions = versions.mix(SAMTOOLS_COLLATE.out.versions)

        SAMTOOLS_FIXMATE(
            fasta,
            fai,
            SAMTOOLS_COLLATE.out.bam
            )
        versions = versions.mix(SAMTOOLS_FIXMATE.out.versions)

        SAMTOOLS_SORT(
            fasta,
            fai,
            SAMTOOLS_FIXMATE.out.bam)
        versions = versions.mix(SAMTOOLS_SORT.out.versions)


        SAMTOOLS_MARKDUP(
            fasta,
             fai,
            SAMTOOLS_SORT.out.bam
            )
        versions = versions.mix(SAMTOOLS_MARKDUP.out.versions)
        bams_ch = SAMTOOLS_MARKDUP.out.bam
        multiqc = multiqc.mix(SAMTOOLS_MARKDUP.out.json)
emit:
    bams  = SAMTOOLS_MARKDUP.out.bam
    multiqc
    versions
}
