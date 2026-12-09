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
include { SEQKIT_SPLIT2   } from '../../../modules/gazoduc-nf/seqkit/split2'
include { flatMapByIndex  } from '../../../modules/utils/functions.nf'

def getPairId(def fastq,def subpart) {
	def f= "${fastq.toRealPath()}"
	if(!f.endsWith("q.gz")) {
		exit(-1,"SEQKIT_SPLIT: expected *q.gz suffix in ${f}")
		}
	def i = f.indexOf(subpart);
	if(i<=0) exit(-1,"SEQKIT_SPLIT: cannot find ${subpart} in ${f}")
	return f.substring(0,i)+"."+f.substring(i+subpart.length());
	}

/** split FASTQ using seqtk split2 */
workflow SEQKIT_SPLIT {
	take:
		_metadata
        paired_end // [meta, R1,R2]
		single_end // [meta, R1]
	main:		
		versions = channel.empty()

		paired_end = paired_end.map{meta,R1,R2->[meta.plus([id_before_seqkit:"${meta.id}"]),R1,R2]}
		single_end = single_end.map{meta,R1   ->[meta.plus([id_before_seqkit:"${meta.id}"]),R1,[]]}

		SEQKIT_SPLIT2(paired_end.mix(single_end))
		versions = versions.mix(SEQKIT_SPLIT2.out.versions)

		r1_ch = SEQKIT_SPLIT2.out.R1.flatMap{row->flatMapByIndex(row,1)}
			.map{meta,R1->[getPairId(R1,".split_R1_part_"),[meta,R1]]}

		r2_ch = SEQKIT_SPLIT2.out.R2.flatMap{row->flatMapByIndex(row,1)}
			.map{meta,R2->[getPairId(R2,".split_R2_part_"),[meta,R2]]}

		paired_end = r1_ch.join(r2_ch,failOnDuplicate:true,failOnMismatch:true)
			.map{key,array1,array2->[array1[0].plus(id:"${key.md5()}"),array1[1],array2[1]]}

		single_end = SEQKIT_SPLIT2.out.R0
			.flatMap{row->flatMapByIndex(row,1)}
			.map{meta,R1->[meta.plus(id:"${R1.toRealPath().toString().md5()}"),R1]}
	
	emit:
		versions
		paired_end
		single_end
		multiqc = channel.empty()
	}
