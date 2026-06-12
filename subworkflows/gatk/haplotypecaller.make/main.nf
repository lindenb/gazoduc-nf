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

include { HAPLOTYPECALLER as HAPCALLER         }  from '../../../modules/gatk/hapcaller2'
include { BCFTOOLS_CONCAT                      }  from '../../../modules/bcftools/concat3'
include { COMBINE_GENOTYPE_GVCFS               }  from '../combinegenotypegvcfs'
include { parseBoolean                         }  from '../../../modules/utils/functions.nf'
include { makeKey                              }  from '../../../modules/utils/functions.nf'
include { flatMapByIndex                       }  from '../../../modules/utils/functions.nf'
//include { FIND_GVCF_BLOCKS                     }  from '../../../modules/jvarkit/findgvcfblocks'
include { GLNEXUS_GENOTYPE                     }  from '../../../modules/glnexus/genotype'
include { BEDTOOLS_MAKEWINDOWS                 }  from '../../../modules/bedtools/makewindows'
include { BED_CLUSTER                          }  from '../../../modules/jvarkit/bedcluster'


List groupByBatch(List Lsrc,int batch_size) {
        try {
			def L0 = Lsrc.collect() //clone
			Collections.sort(L0,(A,B)-> A[0].toRealPath().toString().compareTo(B[0].toRealPath().toString()))
			def L = [];
			int i = 0;
			while(i< L0.size()) {
				def L2 = [];
				while(i< L0.size() && L2.size() < batch_size*2 /* multiply 2 because bam and bai */ ) {
					L2.add(L0[i][0]);//bam
					L2.add(L0[i][1]);//bai
					i++;
					}
				if(L2.size()>0) L.add(L2);
				}
			return L;
			}
        catch(Throwable err) {
                log.warn(String.valueOf(err.getMessage()));
                err.printStackTrace();
                throw err;
                }
        }


workflow HAPLOTYPECALLER_MAKE {
take:
    metadata
    fasta
    fai
    dict
    all_references// meta,fasta_files
    dbsnp // meta,vcf,tbi
    pedigree // meda,ped
    beds // meta,bed
    bams // meta,bam,bai
main:
    versions = Channel.empty()
	multiqc = Channel.empty()

	if(metadata.batch_size==null) {
		log.warn("undefined HAPLOTYPECALLER_MAKE: metatadata.batch_size");
		}

	if((metadata.batch_size as int)<1) {
		throw new IllegalArgumentException("undefined HAPLOTYPECALLER_MAKE: metadata.batch_size as <1");
		}

	/* checl all beds have an unique ID */
	beds.map{meta,bed->[meta.id,bed]}
		.groupTuple()
		.filter{it[1].size()!=1}
		.map{throw new IllegalArgumentException("In HAPLOTYPECALLER bed should have a unique id"); return it;}


	dispatch_ch = bams
		.map{_meta,bam,bai->[bam,bai]}
		.collect(flat:false)
		.flatMap(array->groupByBatch(array, ((metadata.batch_size?:10) as int)))
		.map{array->[array.sort()]}//protect array
		.combine(beds)
		.multiMap{array,meta,bed->
			bed: [meta.plus(vcf_id:meta.id),bed]
			bams: [meta.plus(vcf_id:meta.id,id:makeKey(array)),array]
			}
		
    HAPCALLER(
        fasta,
        fai,
        dict,
        all_references,
       	dispatch_ch.bed,
	   	dispatch_ch.bams
        )
    versions  = versions.mix(HAPCALLER.out.versions)

	gvcf_tbi_ch = HAPCALLER.out.gvcf.flatMap{row->flatMapByIndex(row,1)}
		.combine(HAPCALLER.out.tbi.flatMap{row->flatMapByIndex(row,1)})
		.filter{meta1,vcf,meta2,tbi->meta1.id==meta2.id && meta1.vcf_id==meta2.vcf_id && tbi.name=="${vcf.name}.tbi"}
		.map{meta1,vcf,_meta2,tbi->[meta1,vcf,tbi]}

	if(metadata.with_split_bed==null || parseBoolean(metadata.with_split_bed)) {
		BEDTOOLS_MAKEWINDOWS(beds)
		versions  = versions.mix(BEDTOOLS_MAKEWINDOWS.out.versions)

		BED_CLUSTER(dict,BEDTOOLS_MAKEWINDOWS.out.bed)
		versions  = versions.mix(BED_CLUSTER.out.versions)


		gvcfs_ch = BED_CLUSTER.out.bed
			.map{meta,bed->[meta,bed instanceof List?bed:[bed]]}
			.flatMap{row->flatMapByIndex(row,1)}
			.combine(gvcf_tbi_ch)
			.filter{meta1,_block_bed, meta2, _vcf,_tbi->meta1.id == meta2.vcf_id}
			.map{_meta1,block_bed, _meta2, vcf,tbi->[[id:block_bed.baseName],vcf,tbi,block_bed]}
		}
	else
		{
		gvcfs_ch = beds.combine(gvcf_tbi_ch)
				.filter{meta1,_block_bed, meta2, _vcf,_tbi->meta1.id == meta2.vcf_id}
				.map{_meta1,block_bed, _meta2, vcf,tbi->[[id:block_bed.baseName],vcf,tbi,block_bed]}
		}


	vcf_out = Channel.empty()

	if(metadata.gvcf_merge_method==null) {
		log.warn("if(HAPLOTYPECALLER: gvcf_merge_method undefined")
		}
	if(metadata.gvcf_merge_method==null  || metadata.gvcf_merge_method.equalsIgnoreCase("combinegvcfs")) {
		COMBINE_GENOTYPE_GVCFS(
			metadata,
			fasta,
			fai,
			dict,
			dbsnp,
			gvcfs_ch
			)
		versions  = versions.mix(COMBINE_GENOTYPE_GVCFS.out.versions)
		multiqc  = versions.mix(COMBINE_GENOTYPE_GVCFS.out.multiqc)
		vcf_out = COMBINE_GENOTYPE_GVCFS.out.vcf
		}
	else if(metadata.gvcf_merge_method.equalsIgnoreCase("glnexus")) {
		ch2 = gvcfs_ch
			.map{_meta,gvcf,tbi,bed->
				[
				bed.toRealPath(),
				[gvcf,tbi]
				]}
			.groupTuple()
			.map{bed,vcf_files->[bed,vcf_files.flatten().sort()]}//need sort here to have the same key below
			.map{bed,vcf_files->[
				[id:makeKey([bed,vcf_files])],
				bed,
				vcf_files
				]}
			.multiMap{meta,bed_file,vcf_files->
				bed: [meta,bed_file]
				vcf: [meta,vcf_files]
				}
		GLNEXUS_GENOTYPE(
		        ch2.bed,
		       	[[id:"noconfig"],[]],
		        ch2.vcf
		        )
		versions  = versions.mix(GLNEXUS_GENOTYPE.out.versions)
		vcf_out = GLNEXUS_GENOTYPE.out.vcf
		}
	else
		{
		throw new IllegalArgumentException("unknown meta.gvcf_merge_method = ${metadata.gvcf_merge_method}.");
		}
    vcf_bed_ch = vcf_out    


    BCFTOOLS_CONCAT(
        vcf_out.map{meta,vcf,tbi,bed->[vcf,tbi]}//gvcf,tbi
			.flatMap()
            .collect()
            .map{files->[ [id:"gatkhapcaller"], files.sort() ]}
        )
    versions = versions.mix(BCFTOOLS_CONCAT.out.versions)
	vcf_out = BCFTOOLS_CONCAT.out.vcf

emit:
    versions
	multiqc
    vcf_bed_ch
    vcf = vcf_out
}
