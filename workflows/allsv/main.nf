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

include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { jvarkitJar                               } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref'
include { COMPILE_VERSIONS                         } from '../../modules/versions/main.nf'
include { MULTIQC                                  } from '../../modules/multiqc'
include { BCFTOOLS_CONCAT_NAIVE                    } from '../../modules/bcftools/concat.naive'


workflow {
	versions = channel.empty()
	_multiqc = channel.empty()	

	if(isBlank(params.fasta)) {
		exit(-1,"--fasta missing");
		}
	if(isBlank(params.vcfs)) {
		exit(-1,"--vcfs missing");
		}
	
	def metadata =[id:"svcatalog"]

	PREPARE_ONE_REFERENCE(
		metadata.plus([skip_scatter:true]),
		channel.fromPath(params.fasta)
			.map{f->[[id:f.baseName],f]}
		)
    versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

    MERGE_SV(		
		PREPARE_ONE_REFERENCE.out.fai
			.map{meta,fai->[meta,fai,fai]}
			.splitCsv(sep:'\t',header:false)
			.map{meta,row,fai->[meta.plus(contig:row[0],id:row[0]),fai]}
			.filter{meta,_fai->meta.contig.matches("(chr)[0-9XY]+")}  ,
		PREPARE_ONE_REFERENCE.out.dict,
		[[id:"vcfs"],file(params.vcfs)]
		)
	 versions = versions.mix(MERGE_SV.out.versions)


	BCFTOOLS_CONCAT_NAIVE(
			MERGE_SV.out.vcf
				.map{_meta,vcf_file,tbi->[[id:metadata.id],[vcf_file,tbi]]}
				.groupTuple()
				.map{meta,array->[meta,array.flatten().sort()]}
			)
	versions = versions.mix(BCFTOOLS_CONCAT_NAIVE.out.versions)

	vcfs = BCFTOOLS_CONCAT_NAIVE.out.vcf.mix(BCFTOOLS_CONCAT_NAIVE.out.bcf)


	runOnComplete(workflow)
	}

process MERGE_SV {
label "process_single"
tag "${meta.contig}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
	tuple val(meta ),path(fai)
	tuple val(meta2),path(dict)
	tuple val(meta3),path(vcfs)
output:
	tuple val(meta),path("*.bcf"),path("*.csi"),emit:vcf
	path("versions.yml"),emit:versions
script:
	def prefix= "${meta.contig}"
  	def jvm = task.ext.jvm?:"-Djava.io.tmpdir=TMP"
	def recode_alleles = true
"""
mkdir -p TMP

awk -F '\t' '(\$1 == "${meta.contig}") {printf("%s\t0\t%s\\n",\$1,\$2);}' '${fai}' > TMP/jeter.bed


java ${jvm} -jar ${jvarkitJar()} vcfconcat \\
			--filter-genotypes \\
			--merge \\
			--bed TMP/jeter.bed \\
			"${vcfs}" |\\
		bcftools view -e 'SVTYPE="BND"' -O u |\\
		bcftools sort --max-mem ${task.memory.giga} -T TMP/sort -O v |\\
		java ${jvm} -jar ${jvarkitJar()} vcfcollapse |\\
		bcftools +fill-tags - -- -t AN,AC,AF,NS |\\
		bcftools view -O b -o TMP/jeter.bcf

if ${recode_alleles}
then

cat << '__EOF__' > TMP/jeter.awk
function makeSym(idx,a) {
        if(!(a ~ /^[ATGCNatgnc]+\$/)) return a;
        if(idx==0) return "N";
        return sprintf("<ALT%dL%d>",idx,length(a));
        }
BEGIN   {
        FS="\t";
        }

/^#/ {
        print;
        next;
        }

        {
        OFS="\t";
        \$4 = makeSym(0,\$4);
        N=split(\$5,a,/[,]/);
        S="";
        for(i=1;i<=N;i++) {
                S=sprintf("%s%s%s",S,(i>1?",":""),makeSym(i,a[i]));
                }
        \$5=S;
        print;
        }
__EOF__

bcftools view TMP/jeter.bcf |\\
	awk -F '\t' -f TMP/jeter.awk |\\
	bcftools view -O b -o TMP/jeter2.bcf

mv TMP/jeter2.bcf TMP/jeter.bcf

fi

cat << '__EOF__' > TMP/jeter.code

final VariantContextBuilder vc = new VariantContextBuilder(variant);
vc.attribute("N_FILTERED", variant.getGenotypes().stream().filter(G->G.hasAltAllele()  && G.isFiltered()).count());
vc.attribute("N_SAMPLES", variant.getGenotypes().stream().filter(G-> G.hasAltAllele()).count());
vc.attribute("N_PASS_SAMPLES", variant.getGenotypes().stream().filter(G-> G.hasAltAllele() && !G.isFiltered()).count());
int len= variant.getLengthOnReference();
if(variant.hasAttribute("SVLEN")) {
	len = variant.getAttributeAsInt("SVLEN",0);
	if(len<0) len=-len;
	}
vc.attribute("ABS_SVLEN", len);

if( vc.getGenotypes().stream().filter(G->G.hasAltAllele()).allMatch(G->G.isFiltered()) ) {
	vc.filter("ALL_FILTERED");
	}
else
	{
	vc.passFilters();
	}


return vc.make();
__EOF__


bcftools view TMP/jeter.bcf |\\
	awk '/^#CHROM/ {
		printf("##INFO=<ID=N_FILTERED,Number=1,Type=Integer,Description=\\"Number of filtered Genotypes with ALT.\\">\\n");
		printf("##INFO=<ID=N_SAMPLES,Number=1,Type=Integer,Description=\\"Number  Genotypes with ALT.\\">\\n");
		printf("##INFO=<ID=N_PASS_SAMPLES,Number=1,Type=Integer,Description=\\"Number of PASSing Genotypes with ALT.\\">\\n");
		printf("##INFO=<ID=ABS_SVLEN,Number=1,Type=Integer,Description=\\"ABS(SVLEN).\\">\\n");
		printf("##FILTER=<ID=ALL_FILTERED,Description=\\"All genotypes are filtered\\">\\n");
		}
		{
		print
		}' |\\
	java ${jvm} -jar ${jvarkitJar()} vcffilterjdk -f TMP/jeter.code |\\
	bcftools view -O b -o TMP/jeter2.bcf

mv TMP/jeter2.bcf TMP/jeter.bcf


bcftools index -f TMP/jeter.bcf

mv  TMP/jeter.bcf "${prefix}.bcf"
mv  TMP/jeter.bcf.csi "${prefix}.bcf.csi"

touch versions.yml
"""
}
