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
include { makeKey                                 }  from '../../../modules/utils/functions.nf'
include { BCFTOOLS_MERGE as BCFTOOLS_MERGE_LEVEL1 }  from '../../../modules/bcftools/merge'
include { BCFTOOLS_MERGE as BCFTOOLS_MERGE_LEVEL2 }  from '../../../modules/bcftools/merge'

workflow BCFTOOLS_MERGE {
take:
	metadata
	beds // meta,bed
	vcfs //meta,vcf,tbi
main:
	versions = channel.empty()
	
	if(metadata.limit==null || (metadata.limit as int)<2) {
		exit(-1,"BCFTOOLS_MERGE.limit must be defined and >1 : ${metadata.limit}")
		}

	count = vcfs.count()
	count2 = count.map{C->
		def n = (java.lang.Math.sqrt(C) as int)
		def limit =( (metadata.limit?:10) as int)
		if(n< limit) n=limit;
		return n;
		}
	ch1 = vcfs.collect(flat:false)
		.map{row->row.sort{A,B->A[0].id <=> B[0].id}}
		.map{array->[array]}//wrap in one array
		.combine(count2)
		.flatMap{row,count->row.collate(count)}
		.map{row->row.collectMany{t->[[t[1],t[2]]]}}
		.map{row->[[id:makeKey(row)],row]}
		.combine(beds)
		.multiMap{meta1,row,meta2,bed->
			bed:  [meta2,bed]
			vcfs: [meta1.plus([bed_id:"${meta2.id}"]),row.flatten()]
			}
	
	BCFTOOLS_MERGE_LEVEL1(ch1.bed, ch1.vcfs)
	versions = versions.mix(BCFTOOLS_MERGE_LEVEL1.out.versions)
	
	ch2 = BCFTOOLS_MERGE_LEVEL1.out.vcf
		.mix(BCFTOOLS_MERGE_LEVEL1.out.bcf)
		.map{meta,vcf,tbi->[meta.plus(id:meta.bed_id),[vcf,tbi]]}
		.groupTuple()
		.branch{_meta,files->
			need_step2: files.size()>1
			ok: true
		}
	
	out_vcf = ch2.ok.map{meta,array->[meta,array[0],array[1]]}
	

	ch3 = ch2.need_step2
		.combine(beds)
		.filter{meta1,_files,meta2,_bed->meta1.bed_id==meta2.id}
		.multiMap{meta1,row,meta2,_bed->
			bed:  [meta2,[]] // in config you must use '--no-index'
			vcfs: [meta1,row.flatten().sort()]
			}
	
	BCFTOOLS_MERGE_LEVEL2(ch3.bed, ch3.vcfs)
	versions = versions.mix(BCFTOOLS_MERGE_LEVEL2.out.versions)
	
	out_vcf = out_vcf.mix(BCFTOOLS_MERGE_LEVEL2.out.vcf)
		.mix(BCFTOOLS_MERGE_LEVEL2.out.bcf)

emit:
	versions
	multiqc = channel.empty()
	vcf = out_vcf
}

