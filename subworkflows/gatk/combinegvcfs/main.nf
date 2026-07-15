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
include { COMBINEGVCFS as HC_COMBINE1 } from '../../../modules/gatk/combinegvcfs'
include { COMBINEGVCFS_MAKE           } from '../../../modules/gatk/combinegvcfs.make'
include { COMBINEGVCFS as HC_COMBINE2 } from '../../../modules/gatk/combinegvcfs'
include { makeKey                     } from '../../../modules/utils/functions.nf'
include { parseBoolean                } from '../../../modules/utils/functions.nf'
include { flatMapByIndex              } from '../../../modules/utils/functions.nf'

/**
factor : when using COMBINEGVCFS_MAKE we can parallelize 10x in the same process
*/
List makeSQRT(def bed,def vcf_files,def factor) {
	def L = vcf_files.sort();
	def n = (int)Math.ceil(Math.sqrt(L.size()));
	if(n< 25) n=25;
	def returnList = [];
	def i=0;
	while(i< L.size()) {
		def currList = [];
		while(i< L.size() && currList.size() < n*factor ) {
			currList.add(L.get(i));
			i++;
			}
		 if(!currList.isEmpty()) returnList.add([bed,currList]);
		}
	return returnList;
	}


workflow COMBINE_GVCFS {
take:
    metadata
    fasta
    fai
    dict
    gvcfs_bed // [meta, gvcfgz, gvcfgz_tbi, bed]

main:
    versions= channel.empty()
    multiqc = channel.empty()

	if(metadata.use_combinegvcf_make==null) {
		log.warn("COMBINE_GVCFS: use_combinegvcf_make undefined")
		}

	def use_combinegvcf_make = (metadata.use_combinegvcf_make==null || parseBoolean(metadata.use_combinegvcf_make));

	ch1 = gvcfs_bed.map{meta,gvcf,tbi,bed ->
				[
				bed.toRealPath(),
				[gvcf,tbi]
				]}
			.groupTuple()
			.flatMap{bed,vcf_files->makeSQRT(bed,vcf_files,(use_combinegvcf_make?10:1))} /*  when using COMBINEGVCFS_MAKE we can parallelize 10x in the same process */
			.map{bed,vcf_files->[bed,vcf_files.flatten().sort()]}
			.map{bed,vcf_files->[[id:makeKey([bed,vcf_files]),vcf_id:makeKey(bed)],vcf_files,bed]}
			


	if(use_combinegvcf_make) {

		COMBINEGVCFS_MAKE(
			fasta,
			fai,
			dict,
			ch1
			)
		versions = versions.mix(COMBINEGVCFS_MAKE.out.versions)

		distinct_bed_ch = gvcfs_bed
			.map{_meta,_gvcf,_tbi,bed->[[id:makeKey(bed)],bed]}
			.unique()


		gvcf_tbi_ch = COMBINEGVCFS_MAKE.out.gvcf.flatMap{row->flatMapByIndex(row,1)}
			.combine(COMBINEGVCFS_MAKE.out.tbi.flatMap{row->flatMapByIndex(row,1)})
			.filter{meta1,vcf,meta2,tbi->meta1.id==meta2.id && meta1.vcf_id==meta2.vcf_id && tbi.name=="${vcf.name}.tbi"}
			.map{meta1,vcf,_meta2,tbi->[meta1,vcf,tbi]}
	
		gvcf_tbi_bed_ch = gvcf_tbi_ch
			.combine(distinct_bed_ch)
			.filter{meta1,_vcf,_tbi,meta2,_bed->meta1.vcf_id==meta2.id}
			.map{meta1,gvcf,tbi,meta2,bed->[meta1,gvcf,tbi,bed]}		
		}
	else
		{
		
		
		HC_COMBINE1(
			fasta,
			fai,
			dict,
			ch1
			)
		versions = versions.mix(HC_COMBINE1.out.versions)

		gvcf_tbi_bed_ch = HC_COMBINE1.out.gvcf
		}
		
	ch2 =gvcf_tbi_bed_ch
		.map{meta,gvcf,tbi,bed->[
			bed.toRealPath(),
			[gvcf,tbi]
		]}
		.groupTuple()
		.branch {bed,vcf_files->
			need_combine2:vcf_files.size()>1
			other:true /* only one gvcf for one bed, no need to combine a second level */
			}

	//ch2.need_combine2.view()	
	
	/** reformat channel for Combine2  */
	need_combine2 = ch2.need_combine2
		.map{bed,vcf_files->[bed,vcf_files.flatten().sort()]}
		.map{bed,vcf_files->[
			[id:makeKey([bed,vcf_files])],
			vcf_files,
			bed
			]}
	
	HC_COMBINE2(
		fasta,
		fai,
		dict,
		need_combine2
		)
	versions = versions.mix(HC_COMBINE2.out.versions)
	
	combined = ch2.other
		.map{bed,vcf_files->[bed,vcf_files.flatten()]}
		.map{bed,vcf_files->[
			vcf_files.find{it.name.endsWith(".vcf.gz")},
			vcf_files.find{it.name.endsWith(".vcf.gz.tbi")},
			bed
			]}
		.map{vcf,tbi,bed->[
			[id:makeKey(bed)],
			vcf,
			tbi,
			bed
			]}
		.mix(HC_COMBINE2.out.gvcf)

	gvcf = combined

emit:
    versions
	multiqc
	gvcf
}
