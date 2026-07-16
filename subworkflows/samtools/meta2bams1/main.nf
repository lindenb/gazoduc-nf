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
include {assertKeyExistsAndNotEmpty          } from '../../../modules/utils/functions.nf'
include {isBlank                             } from '../../../modules/utils/functions.nf'
include {SAMTOOLS_SAMPLES                    } from '../../../modules/samtools/samples'

workflow META_TO_BAMS {
take:
	metadata
	fasta
	fai
	metas
main:
	versions = channel.empty()

	ch1 = metas
		.map{t->assertKeyExistsAndNotEmpty(t,"bam")}
		.branch{t->
			no_sample: t.sample==null || t.sample.isEmpty() || t.sample.equals(".")
			with_sample: true
			}

	ch2 = ch1.no_sample.map{t->[file(t.bam).toRealPath(),t]}
	
	SAMTOOLS_SAMPLES(
		fasta
			.mix(fai)
			.map{_meta,f->f}
			.collect()
			.map{t->[[id:"ref"],t.sort()]},
		ch2
			.map{bam,_meta->bam}
			.collect()
			.map{t->[[id:"bams"],t.sort()]}
		)
	versions = versions.mix(SAMTOOLS_SAMPLES.out.versions)

	
	ch3 = SAMTOOLS_SAMPLES.out.samplesheet
		.map{t->t[1]}
		.splitCsv(sep:'\t',header:false)
		.map{t->if(isBlank(t[0])) exit(-1,"No sample name for ${t}"); return t;}
		.map{t->if(t.size()< 2 || isBlank(t[2])) exit(-1,"Not same reference for ${t}"); return t;}
		.map{row->[file(row[1]).toRealPath().toString(),[sample:row[0]]]}
	
	
	fixed_sample_ch= ch2
		.map{bam,meta->[bam.toRealPath().toString(),meta]}
		.join(ch3, failOnDuplicate:true, failOnMismatch:true)
		.map{_bam,meta1,meta2->meta2.plus(meta1)}
	
	bams_out = ch1.with_sample
		.mix(fixed_sample_ch)
        .map{t->if(!(t.bam.endsWith(".cram") || t.bam.endsWith(".bam"))) exit(-1,"${t}.bam should end with bam or cram"); return t;}
		.map{t->t.bai?t : (t.bam.endsWith(".bam") ? t.plus(["bai":t.bam+".bai"]):  t.plus(["bai":t.bam+".crai"]))}
		.map{t->t.id!=null?t:t.plus(id:t.sample)}
		.map{t->assertKeyExistsAndNotEmpty(t,"id")}
		.map{t->[
            t.findAll{k,v->!k.matches("(bam|bai|fasta|fai|dict)") && !isBlank(v)},
            file(t.bam),
            file(t.bai)
            ]};

	if(metadata.with_test_unique_id==null || metadata.with_test_unique_id==true) {
     	bams_out.map{t->t[0].id}.unique().count()
     		.combine(bams_out.map{t->t[0].id}.count())
     		.filter{c1,c2->c1!=c2}
     		.subscribe{_t->exit(-1,"input contains same duplicate samples");}
     	}

emit:
	versions
	bams = bams_out

}
