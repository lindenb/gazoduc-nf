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

include {MANTA_SINGLE              } from '../../modules/manta/single'
include {MANTA_MULTI               } from '../../modules/manta/multi'
include {MANTA_CANDIDATESV         } from '../../modules/manta/candidateSV'
include {MANTA_CONVERT_INVERSION   } from '../../modules//manta/convert.inversion'
include {TRUVARI_COLLAPSE          } from '../../modules/truvari/collapse'
include {isBlank                   } from '../../modules/utils/functions'


workflow MANTA {
take:
	metadata
        fasta
        fai
        dict
        bams
	optional_bed
main:
        versions = channel.empty()
        multiqc = channel.empty()

        group_by_batch = bams.map{meta,bam,bai->
                if(!isBlank(meta.batch)) return [meta,bam,bai];
                return [meta.plus(batch:meta.id),bam,bai];
                }
            .map{meta,bam,bai->[meta.batch,meta,bam,bai]}
            .groupTuple()
            .branch{_batch_id,metas,_bams,_bais->
                single: metas.size()==1
                multi: true
                }
	

        diploidSV_ch = channel.empty()
        candidateSV =  channel.empty()

        MANTA_SINGLE(
                fasta,
                fai,
                dict,
                optional_bed,
                group_by_batch.single.map{_batch_id,metas,xbams,bais->[metas[0],xbams[0],bais[0]]}
                )
        versions = versions.mix(MANTA_SINGLE.out.versions)
        diploidSV_ch = diploidSV_ch.mix( MANTA_SINGLE.out.diploidSV)
        candidateSV = candidateSV.mix( MANTA_SINGLE.out.candidateSV)


         MANTA_MULTI(
                fasta,
                fai,
                dict,
                optional_bed,
                group_by_batch.multi
                        .map{batch_id,_metas,bam_files,bais->[[id:batch_id],bam_files.plus(bais).flatten().sort()]}.view()
                )
        versions = versions.mix(MANTA_MULTI.out.versions)
        diploidSV_ch = diploidSV_ch.mix( MANTA_MULTI.out.diploidSV)
        candidateSV = candidateSV.mix( MANTA_MULTI.out.candidateSV)



        MANTA_CONVERT_INVERSION(
                fasta,
                fai,
                dict,
                diploidSV_ch
                )
        versions = versions.mix(MANTA_CONVERT_INVERSION.out.versions)


        ch1 = MANTA_CONVERT_INVERSION.out.vcf
                .map{t->[t[1],t[2]]}
                .flatten()
                .collect()
                .filter{t->t.size()>2} // NO need to run truvari if there is only one vcf and one tbi
                .map{t->[[id:"manta"],t.sort()]}
                


        MANTA_CANDIDATESV(candidateSV)
        versions = versions.mix(MANTA_CANDIDATESV.out.versions)
        

	if(metadata.with_truvari==null) {
		log.warn("MANTA: meta.with_truvari undefined")
		}        

	if(metadata.with_truvari==null || metadata.with_truvari==true) {
                fasta2  = bams
                        .count()
                        .filter{t->t>1}
                        .combine(fasta)
                        .map{_count,meta,fa->[meta,fa]}
                        .first()
                        
	        TRUVARI_COLLAPSE(
			fasta2,
			fai,
			dict,
			ch1
			)
        	versions = versions.mix(TRUVARI_COLLAPSE.out.versions)
		}
emit:
        versions
        multiqc
}
