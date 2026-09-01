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
include { BCFTOOLS_QUERY as BCFTOOLS_VCF_TO_BED    } from '../../modules/bcftools/query'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_SITES     } from '../../modules/bcftools/view'
include { JVARKIT_VCFGNOMADSV                      } from '../../modules/jvarkit/vcfgnomadsv'
include { GTF_ANNOTATION                           } from '../../modules/gtf/annot1'
include { DOWNLOAD_CHROM_INFO                      } from '../../modules/ucsc/download.chrominfo'
include { BED_TO_BIGBED                            } from '../../modules/ucsc/bed2bigbed'
include { ECHO  as ECHO_AS                         } from '../../modules/utils/echo'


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

	vcf_ch = MERGE_SV.out.vcf.map{meta,vcf_file,_tbi->[meta,vcf_file]}

	if(parseBoolean(params.with_gnomad) && params.gnomad_sv!=null) {
		JVARKIT_VCFGNOMADSV(
				[[id:"gnomadsv"],file("${params.gnomad_sv}"),file("${params.gnomad_sv}.tbi")],
				vcf_ch
				)
		versions = versions.mix(JVARKIT_VCFGNOMADSV.out.versions)
		vcf_ch = JVARKIT_VCFGNOMADSV.out.vcf
		}

	if(params.gtf!=null && parseBoolean(params.with_gtf)) {
		GTF_ANNOTATION(
				PREPARE_ONE_REFERENCE.out.fai,
				[[id:"gtf"],file("${params.gtf}")],
				[[id:"nogeneofinterest"],[]],
				vcf_ch
				)
		versions = versions.mix(GTF_ANNOTATION.out.versions)
		vcf_ch = GTF_ANNOTATION.out.vcf
		}

	BCFTOOLS_CONCAT_NAIVE(
			vcf_ch
				.map{_meta,vcf_file->[[id:metadata.id],vcf_file]}
				.groupTuple()
				.map{meta,array->[meta,array.sort()]}
			)
	versions = versions.mix(BCFTOOLS_CONCAT_NAIVE.out.versions)

	vcf_ch = BCFTOOLS_CONCAT_NAIVE.out.vcf.mix(BCFTOOLS_CONCAT_NAIVE.out.bcf)

	if(parseBoolean(params.with_sites_only)) {
		BCFTOOLS_VIEW_SITES(
			[[id:"nobed"],[]],
			[[id:"nosample"],[]],
			vcf_ch
			)
		versions = versions.mix(BCFTOOLS_VIEW_SITES.out.versions)
		vcf_ch = BCFTOOLS_VIEW_SITES.out.vcf
			.map{meta,vcf->[meta.plus([id:"${meta.id}.sites"]),vcf]}
		}

	if(parseBoolean(params.with_bigbed)) {
		DOWNLOAD_CHROM_INFO(PREPARE_ONE_REFERENCE.out.dict)
		versions = versions.mix(DOWNLOAD_CHROM_INFO.out.versions)

		BCFTOOLS_VCF_TO_BED(vcf_ch)
		versions = versions.mix(DOWNLOAD_CHROM_INFO.out.versions)

		ECHO_AS([
                id:"as",
                here_document: true,
                message:"""
					table allsv
					"allsv"
						(
							string   chrom;              "Reference sequence chromosome or scaffold"
							uint     chromStart;         "Start position in chrom"
							uint     chromEnd;           "End position in chrom"
							string   name;               "ID"
							uint     score;              "Score from 0-1000, derived from p-value"
							char[1]  strand;             "Unused.  Always '.'"
							uint     thickStart;         "Start position in chrom"
							uint     thickEnd;           "End position in chrom"
							uint     itemRgb;            "Red (positive effect) or blue (negative). Brightness reflects pvalue"
							string   svtype;             "SVTYPE"
							uint     svlen;              "SVLEN"
							uint     n_samples;          "number of samples/genotypes"
							uint     n_samples_alt;      "number of samples/genotypes with an alt alleles"
							uint     n_samples_alt_pass; "number of samples/genotypes with an alt alleles and PASSing filters"
							double   f_samples_alt;      "fraction of samples/genotypes with an alt alleles"
							double   f_samples_alt_pass; "fraction of samples/genotypes with an alt alleles and PASSing filters"
						)
                    """
                ])



	    BED_TO_BIGBED(
                BCFTOOLS_VCF_TO_BED.out.output,
                ECHO_AS.out.output,
                DOWNLOAD_CHROM_INFO.out.chromInfo
                )
        versions = versions.mix(BED_TO_BIGBED.out.versions)
		}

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
		bcftools sort --max-mem ${task.memory.giga}G -T TMP/sort -O v |\\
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
vc.attribute("T", variant.getNSamples());
vc.attribute("N_FILTERED", variant.getGenotypes().stream().filter(G->G.hasAltAllele()  && G.isFiltered()).count());
vc.attribute("N_SAMPLES", variant.getGenotypes().stream().filter(G-> G.hasAltAllele()).count());
vc.attribute("F_SAMPLES", variant.getGenotypes().stream().filter(G-> G.hasAltAllele()).count()/ (double)variant.getNSamples());
vc.attribute("F_PASS_SAMPLES", variant.getGenotypes().stream().filter(G->G.hasAltAllele() && !G.isFiltered()).count()/ (double)variant.getNSamples());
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
		printf("##INFO=<ID=F_SAMPLES,Number=1,Type=Float,Description=\\"Fraction of  Genotypes with ALT.\\">\\n");
		printf("##INFO=<ID=F_PASS_SAMPLES,Number=1,Type=Float,Description=\\"Fraction of  Genotypes with ALT.\\">\\n");
		printf("##INFO=<ID=N_PASS_SAMPLES,Number=1,Type=Integer,Description=\\"Number of PASSing Genotypes with ALT.\\">\\n");
		printf("##INFO=<ID=ABS_SVLEN,Number=1,Type=Integer,Description=\\"ABS(SVLEN).\\">\\n");
		printf("##INFO=<ID=T,Number=1,Type=Integer,Description=\\"Number of Genotypes (called or not)\\">\\n");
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
