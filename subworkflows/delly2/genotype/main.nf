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
include { isBlank                       } from '../../../modules/utils/functions.nf'
include { parseBoolean                  } from '../../../modules/utils/functions.nf'
include { CALL_DELLY                    } from '../../../modules/delly2/call'
include { MERGE_GENOTYPES               } from '../../../modules/delly2/mergegt'
include { FILTER_DELLY                  } from '../../../modules/delly2/filter'
include { BCFTOOLS_SORT                 } from '../../../modules/bcftools/sort'
include { BCFTOOLS_INDEX                } from '../../../modules/bcftools/index'
include { JVARKIT_BED_RENAME_CONTIGS    } from '../../../modules/jvarkit/bedrenamechr'
include { JVARKIT_VCF_SET_DICTIONARY  as VCF_SETDICT1  } from '../../../modules/jvarkit/vcfsetdict'
include { JVARKIT_VCF_SET_DICTIONARY  as VCF_SETDICT2  } from '../../../modules/jvarkit/vcfsetdict'

workflow DELLY_GENOTYPE {
take:
	metadata
	fasta_ch
	fai_ch
	dict_ch
    genotype_vcf // meta,vcf,tbi
    exclude_bed_ch //meta,bed
	bams_ch //
main:
    versions = channel.empty()
    multiqc = channel.empty()

    //add fasta-id if needed
    bams_ch = bams_ch.map{meta,bam,bai,fasta,fai,dict->[
        meta.plus(fasta_id: (isBlank(meta.fasta_id) ? fasta.toRealPath().toString().md5() : meta.fasta_id)),
        bam,bai,fasta,fai,dict
        ]}


   // bams_ch.map{meta,bam,bai,fasta,fai,dict->fasta}.unique().collect().view{"fast ${it}"}
   // bams_ch.map{meta,bam,bai,fasta,fai,dict->fasta}.unique().count().view{"count ${it}"}


    all_dict =  bams_ch
         .map{meta,_bam,_bai,_fasta,_fai,dict->[
            [id:meta.fasta_id, fasta_id:meta.fasta_id],
            dict
            ]}
        .groupTuple()
        .map{meta,dicts->[meta,dicts.sort()[0]]}


    dispatch1_ch = exclude_bed_ch
        .combine(all_dict)
        .multiMap{meta1,bed,meta2,dict->
            bed: [meta1.plus(fasta_id:meta2.fasta_id),bed]
            dict: [meta2,dict]
            }
    
    JVARKIT_BED_RENAME_CONTIGS(
        dispatch1_ch.dict,
        dispatch1_ch.bed,
        )
    versions = versions.mix(JVARKIT_BED_RENAME_CONTIGS.out.versions)


    dispatch2_ch = genotype_vcf
        .combine(all_dict)
        .multiMap{meta1,vcf,tbi,meta2,dict->
            vcf: [meta1.plus(fasta_id:meta2.fasta_id),vcf,tbi]
            dict: [meta2,dict]
            }

    VCF_SETDICT1(
        dispatch2_ch.dict,
        dispatch2_ch.vcf
        )
    versions = versions.mix(VCF_SETDICT1.out.versions)

    BCFTOOLS_SORT(VCF_SETDICT1.out.vcf.map{meta,vcf,_tbi->[meta,vcf]})
    versions = versions.mix(BCFTOOLS_SORT.out.versions)

    BCFTOOLS_INDEX(BCFTOOLS_SORT.out.vcf)
    versions = versions.mix(BCFTOOLS_SORT.out.versions)


    dispatch3_ch = JVARKIT_BED_RENAME_CONTIGS.out.bed
        .combine(bams_ch)
        .filter{meta1,_bed,meta2,_bam,_bai,_fasta,_fai,_dict->meta1.fasta_id==meta2.fasta_id}
        .combine(BCFTOOLS_INDEX.out.vcf)
        .filter{meta1,_bed,_meta2,_bam,_bai,_fasta,_fai,_dict,meta3,_vcf,_tbi->meta1.fasta_id==meta3.fasta_id}
        .multiMap{meta1,bed,meta2,bam,bai,fasta,fai,dict,meta3,vcf,tbi->
            exclude: [meta1,bed]
            fasta: [meta2,fasta]
            fai: [meta2,fai]
            dict: [meta2,dict]
            bam : [meta2,bam,bai]
            vcf : [meta3,vcf,tbi]
            }

    CALL_DELLY(
        dispatch3_ch.fasta,
        dispatch3_ch.fai, 
        dispatch3_ch.exclude ,
        dispatch3_ch.vcf,
        dispatch3_ch.bam
        )
    versions = versions.mix(CALL_DELLY.out.versions)

    raw_calls_ch = CALL_DELLY.out.vcf

    VCF_SETDICT2(
        dict_ch,
        raw_calls_ch
        )
    versions = versions.mix(VCF_SETDICT2.out.versions)

    calls_ch  = VCF_SETDICT2.out.vcf

    vcf  = channel.empty()
    if(metadata.with_merge==null || parseBoolean(metadata.with_merge)) {

        MERGE_GENOTYPES(
            calls_ch
                .flatMap{_meta,bcf,csi->[bcf,csi]}
                .collect()
                .map{files->[[id:"${metadata.id?:""}merge"],files.sort()]}
            )
        versions = versions.mix(MERGE_GENOTYPES.out.versions)


        FILTER_DELLY(fasta_ch,fai_ch,MERGE_GENOTYPES.out.vcf)
        versions = versions.mix(FILTER_DELLY.out.versions)

        vcf = FILTER_DELLY.out.vcf
        }

emit:
    raw_calls_ch
    calls_ch 
    vcf
    versions
    multiqc
}
