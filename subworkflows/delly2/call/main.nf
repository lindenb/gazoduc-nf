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
include { MERGE_DELLY                   } from '../../../modules/delly2/merge'
include { JVARKIT_BED_RENAME_CONTIGS    } from '../../../modules/jvarkit/bedrenamechr'
include { JVARKIT_VCF_SET_DICTIONARY    } from '../../../modules/jvarkit/vcfsetdict'

workflow DELLY_CALL {
take:
	metadata
	fasta_ch
	fai_ch
	dict_ch
    exclude_bed_ch //meta,bed
	bams_ch //
main:
    versions = channel.empty()
    multiqc = channel.empty()

    //add fasta-id if needed
    bams_ch = bams_ch.map{meta,bam,bai,fasta,fai,dict->[
        meta.plus(fasta_id:   fasta.toRealPath().toString().md5() ),
        bam,bai,fasta,fai,dict
        ]}
    //bams_ch.view()

    all_dict =  bams_ch
         .map{meta,_bam,_bai,_fasta,_fai,dict->[
            [id:meta.fasta_id, fasta_id:meta.fasta_id],
            dict
            ]}
        .groupTuple()
        .map{meta,dicts->[meta,dicts.sort()[0]]}
        .view()

    //all_dict.count().view{C->"## number of dictionaries : "+C}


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


    dispatch2_ch = JVARKIT_BED_RENAME_CONTIGS.out.bed
        .combine(bams_ch)
        .filter{meta1,_bed,meta2,_bam,_bai,_fasta,_fai,_dict->meta1.fasta_id==meta2.fasta_id}
        .multiMap{meta1,bed,meta2,bam,bai,fasta,fai,dict->
            exclude: [meta1,bed]
            fasta: [meta2,fasta]
            fai: [meta2,fai]
            dict: [meta2,dict]
            bam : [meta2,bam,bai]
            }

    CALL_DELLY(
        dispatch2_ch.fasta,
        dispatch2_ch.fai, 
        dispatch2_ch.exclude ,
        [[id:"nogenotype"],[],[]],
        dispatch2_ch.bam
        )
    versions = versions.mix(CALL_DELLY.out.versions)

    raw_calls_ch = CALL_DELLY.out.vcf

    JVARKIT_VCF_SET_DICTIONARY(
        dict_ch,
        raw_calls_ch
        )
    versions = versions.mix(JVARKIT_VCF_SET_DICTIONARY.out.versions)

    calls_ch  = JVARKIT_VCF_SET_DICTIONARY.out.vcf

    vcf  = channel.empty()
    if(metadata.with_merge==null || parseBoolean(metadata.with_merge)) {
        MERGE_DELLY(
            fasta_ch,
            fai_ch,
            calls_ch
                .map{_meta,bcf,csi->[bcf,csi]}
                .flatten()
                .collect()
                .map{files->[[id:"${metadata.id?:""}merge"],files.sort()]}
            )
        versions = versions.mix(MERGE_DELLY.out.versions)
        vcf = MERGE_DELLY.out.vcf
        }

emit:
    raw_calls_ch
    calls_ch 
    vcf
    versions
    multiqc
}
