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
include { isBlank             } from '../../../modules/utils/functions'
include { parseBoolean        } from '../../../modules/utils/functions'
include { SNPEFF              } from '../../../subworkflows/snpeff'
include { JVARKIT_VCFGNOMAD   } from '../../../modules/jvarkit/vcfgnomad'
include { JVARKIT_VCFFILTERSO } from '../../../modules/jvarkit/vcffilterso'
include { BCFTOOLS_NORM       } from '../../../modules/bcftools/norm'
include { VEP                 } from '../../../subworkflows/vep'
include { BCFTOOLS_BCSQ       } from '../../../modules/bcftools/bcsq'
include { NF_FIRST            } from '../../../subworkflows/nf/first'


workflow FUNCTIONAL_ANNOT_SNV {
take:
    metadata
    fasta
    fai
    dict
    vep_directory // must be channel
    snpeff_directory
    gff3
    gnomad // [meta,gnomad,tbi]
    loeuf // for vep [meta,tabix,tbi]
    spliceai_snv  // [meta,tabix,tbi]
    spliceai_indel  // [meta,tabix,tbi]
    vcf
main:
    versions = channel.empty()
    multiqc = channel.empty()

    

    if(metadata.with_snpeff==null) {
        log.warn("FUNCTIONAL_ANNOT_SNV  : with_snpeff undefined")
        }  
    
    if(metadata.with_vep==null) {
        log.warn("FUNCTIONAL_ANNOT_SNV  : with_vep undefined")
        }
     if(metadata.with_bcftools_csq ==null) {
        log.warn("FUNCTIONAL_ANNOT_SNV  : with_bcftools_csq undefined")
        } 
     if(metadata.with_filterso ==null) {
        log.warn("FUNCTIONAL_ANNOT_SNV  : with_filterso undefined")
        } 
    
    
    if(metadata.with_snpeff==null || parseBoolean(metadata.with_snpeff)) {
        SNPEFF(metadata,
            /** add ucsc name to snpeff dir */
            fasta.combine(snpeff_directory)
                .map{meta1,_fa,meta2,dir->[meta2.plus(ucsc_name:meta1.ucsc_name),dir]}
                .first(),
            vcf)
        versions = versions.mix(SNPEFF.out.versions)
        multiqc = multiqc.mix(SNPEFF.out.multiqc)
        vcf = SNPEFF.out.vcf
        }

     if(metadata.with_bcftools_csq==null || parseBoolean(metadata.with_bcftools_csq)) {
        BCFTOOLS_BCSQ(
            fasta,
            fai,
            gff3,
            vcf)
        versions = versions.mix(BCFTOOLS_BCSQ.out.versions)
        vcf = BCFTOOLS_BCSQ.out.vcf
        }

  

    if(metadata.with_vep ==null || parseBoolean(metadata.with_vep)) {
        VEP(
            metadata,
            fasta,
            fai,
            dict,
            vep_directory,
            gnomad,
            loeuf,
            spliceai_snv,
            spliceai_indel,
            vcf
            )
        versions = versions.mix(VEP.out.versions)
        vcf = VEP.out.vcf
        }
     if(metadata.with_filterso==null || parseBoolean(metadata.with_filterso)) {
        JVARKIT_VCFFILTERSO(vcf)
        versions = versions.mix(JVARKIT_VCFFILTERSO.out.versions)
        vcf = JVARKIT_VCFFILTERSO.out.vcf
        
    }
emit:
    vcf
    versions
    multiqc
}
