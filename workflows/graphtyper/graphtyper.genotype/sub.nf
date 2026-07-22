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
String toFilePath (String contig,String start,String end) {
	def dir2 = contig+":"+start+"-"+end;
	dir2 = dir2.md5();
	dir2 = ""+workflow.workDir + "/TMP_VCFS/" + contig + "/" + dir2.substring(0,2) + "/" + dir2.substring(2,4) + "/"+ params.prefix + contig + "_" + ((start as int)-1) +"_" + end + ".bcf";
	return dir2;
	}


String toFailedPath(String contig,String start,String end) {
	return toFilePath(contig,start,end)+".failed";
	}


def touchFailed(String contig,String start,String end) {
	def f1 = new java.io.File(toFailedPath(contig,start,end));
	System.err.println("Create FAILED file "+f1);
	f1.getParentFile().mkdirs();
	f1.createNewFile();
	return [contig,start,end];
	}
/*
def splitIntervals(chrom,start1,end1) {
	try {
	int start = (start1 as int) - 1;
	int end = (end1 as int);
	int length = end-start ;
	int l2 = Math.max(1,(int)(length/10));
	def L = [];
	if(l2>=length) {System.err.println("Skipping ${chrom}:${start1}-${end1}") ; return L;}
	while(start<end) {
		L.add([chrom , String.valueOf(start+1) , String.valueOf(Math.min(start+l2,end))]);
		start+=l2;
		}
	return L;
	} catch(Throwable err) {
		System.err.println("BOUM in splitIntervals '${chrom}:${start1}-${end1}'");
		err.printStackTrace();
		throw err;
		}
	}*/


def splitIntervals(chrom, start1, end1) {
    try {
        def start = (start1 as int) - 1
        def end = (end1 as int)
        def length = end - start
        def l2 = Math.max(1, (int)(length / 10))
        def L = []

        if (l2 >= length) {
            System.err.println("Skipping ${chrom}:${start1}-${end1}")
            return L
        }

        // Replace while loop with a functional range + collect
        def steps = (start..<end).step(l2)
        L = steps.collect { s ->
            [chrom, String.valueOf(s + 1), String.valueOf(Math.min(s + l2, end))]
        }

        return L
    } catch (Throwable err) {
        System.err.println("BOUM in splitIntervals '${chrom}:${start1}-${end1}'")
        err.printStackTrace()
        throw err
    }
}


workflow DIVIDE_AND_CONQUER {
	take:
		level
		samplesheet
		intervals
	main:
		ok_ch = channel.empty()

		intervals.branch {t->
			done : file(toFilePath(t[0], t[1], t[2])).exists() && file(toFilePath(t[0], t[1], t[2])+".csi").exists()
			known_to_fail: file(toFailedPath(t[0], t[1], t[2])).exists()
			todo: true
			}.set{branch1}


		//branch1.done.view{"ALREADY DONE: ${it[0]+":"+it[1]+"-"+it[2]}"}

		
		ok_ch = ok_ch.mix(branch1.done.map{t->[ t[0], file(toFilePath(t[0], t[1], t[2])) ]})


		sentinel_ch = branch1.todo.map{t->[ [t[0], t[1], t[2] ], file("NO_VCF")]}
        	call_ch = GRAPHTYPER(level, samplesheet, branch1.todo)

        	call_ch.output.map{t->[ [ t[0], t[1], t[2] ], t[3] ]}
			.mix(sentinel_ch)
			.groupTuple()
        	        .branch {t->
                	        failed : t[1].size()==1
                        	ok: true
	                }.set{result_ch}


		//result_ch.ok.view{"OK: ${it[0][0]+":"+it[0][1]+"-"+it[0][2]}"}

		ok_ch = ok_ch.mix( result_ch.ok.map{t->[t[0][0], file(toFilePath(t[0][0],t[0][1],t[0][2])) ]} )

		failed1_ch = result_ch.failed
			.map{t->[t[0][0], t[0][1], t[0][2]]} 

		failed1_ch
			.map{t->touchFailed(t[0],t[1],t[2])}
			.view{t->"FAILED: ${t[0]+":"+t[1]+"-"+t[2]}"}

				

		failed_ch= failed1_ch
			.mix(branch1.known_to_fail)
			.flatMap{t->splitIntervals(t[0],t[1],t[2])}

	emit:
		ok = ok_ch
		failed= failed_ch
	}

def isClusterError(task) {
	if(task==null) return false;
	if(task.previousException == null) return false;
	def s = task.previousException.message;
	if(s.startsWith("Error submitting process ") && s.endsWith("for execution")) {
		return true;
		}
	return false;
	}

process GRAPHTYPER {
label "process_single"
tag "(level ${level}) ${contig}:${start}-${end}"
conda "${moduleDir}/../../../conda/graphtyper.yml"
afterScript "rm -rf TMP TMP2"
 errorStrategy  {isClusterError(task)?"terminate":"ignore"}
input:
	val(level)
	path(samplesheet)
	tuple val(contig),val(start),val(end)
output:
	tuple val(contig), val(start),val(end), path("*.flag"),emit:output
script:
	def outputname = toFilePath(contig,start,end)
	def copy_bams = (level > 3)
	


if(file(outputname).exists() && file(outputname+".csi").exists())
"""
echo "${outputname}" > "${contig}_${start}_${end}.flag"
"""
else
"""
module  load jvarkit
mkdir -p TMP
mkdir -p TMP2
export TMPDIR=\${PWD}/TMP
set -x


cut -f 3 "${samplesheet}" > TMP/bams.list
awk -F '\t' '{print ((\$5*.1.0)/(\$2*1.0));}' "${samplesheet}"  > TMP/cov_by_readlen.txt


if ${copy_bams} ; then

	mkdir -p TMP/BAMS
	# don't forget to erase previous original list....
	rm TMP/bams.list
	i=1
	cut -f 3 "${samplesheet}" | while read SAM
	do
		echo "\$i : \${SAM}" 1>&2

		# extract reads in regions
		samtools view --uncompressed -O BAM  -T "${params.fasta}" "\${SAM}" "${contig}:${start}-${end}" |\\
			java -jar \${HOME}/jvarkit.jar samrmdupnames \\
				-R "${params.fasta}" \\
				--validation-stringency SILENT \\
				--samoutputformat BAM \\
				--bamcompression 0 |\\
			samtools view --reference "${params.fasta}" \\
				 -O BAM -o TMP/BAMS/tmp.jeter.bam
		
		samtools index -@ "${task.cpus}" TMP/BAMS/tmp.jeter.bam

		mv -v "TMP/BAMS/tmp.jeter.bam" "TMP/BAMS/tmp.\${i}.bam"
		mv -v "TMP/BAMS/tmp.jeter.bam.bai" "TMP/BAMS/tmp.\${i}.bam.bai"

		echo "TMP/BAMS/tmp.\${i}.bam" >> TMP/bams.list

		i=\$((i+1))

	done

	test -s TMP/bams.list
fi



graphtyper genotype \\
	"${params.fasta}" \\
	--output=TMP2 \\
	--force_no_copy_reference \\
	--force_use_input_ref_for_cram_reading \\
	--sams=TMP/bams.list \\
	--region="${contig}:${start}-${end}" \\
	--threads=${task.cpus}

rm -rf "TMP2/input_sites"

find TMP2 -type f -name "*.vcf.gz"  | while read F
do
	bcftools query -l "\${F}" | LC_ALL=C sort -T .  > TMP/ordered.samples.txt
	test -s TMP/ordered.samples.txt
	
	bcftools view  --threads ${task.cpus} -O b -o "\${F}.bcf"  --samples-file TMP/ordered.samples.txt "\${F}"
	bcftools index --threads ${task.cpus} "\${F}.bcf"
	echo "\${F}.bcf" >> TMP/merge.bcf.list
	rm "\${F}" "\${F}.tbi"
done


bcftools concat -a --file-list TMP/merge.bcf.list --threads ${task.cpus} -O b9 --write-index -o TMP/merged.bcf

mkdir -p  `dirname "${outputname}"`
mv -v TMP/merged.bcf "${outputname}"
mv -v TMP/merged.bcf.csi "${outputname}.csi"

echo "${outputname}" > "${contig}_${start}_${end}.flag"
"""
}
