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
include { jvarkitJar  } from '../../../modules/utils/functions.nf'

process JVARKIT_FILTER_LOWQUAL {
	label "process_single"
	conda "${moduleDir}/../../../conda/bioinfo.01.yml"
	afterScript "rm -rf TMP"
	tag "${meta.id?:vcf.name}"
	input:
		tuple val(meta ),path(vcf)
	output:
		tuple val(meta ),path("*.vcf.gz"),emit:vcf
		path("versions.yml"),emit:versions
	script:
		def args1 = task.ext.args1?:""
		def args2 = task.ext.args2?:""
		def prefix  = task.ext.prefix?:"${meta.id}.lowqual"
        
		def minRatioSingleton = task.ext.ad_ratio?:0.2
        def minGQ = task.ext.minGQ?:60
        def minDP = task.ext.minDP?:10
        def maxDP = task.ext.maxDP?:300
	def f_missing = task.ext.f_missing?:0.1
	def FS = task.ext.FS?:60
	def QD = task.ext.QD?:2.0
	def SOR= task.ext.SOR?:3.0
	"""
	hostname 1>&2
	set -o pipefail

	mkdir -p TMP

cat << EOF > TMP/jeter.code
final  VariantContextBuilder vcb = new VariantContextBuilder(variant);

if(  variant.getGenotypes().stream().anyMatch(G->G.isHet() && G.hasAD()) &&
     variant.getGenotypes().stream()
    .filter(G->G.isHet() && G.hasAD())
    .map(G->G.getAD())
    .filter(A->A.length>=2)
    .allMatch(A0->{
	// if more than 2 item in AD heterozgous, sort and keep the two highest
	final int[] A= Arrays.copyOf(A0, A0.length);
	Arrays.sort(A);
	final int a0 = A[A.length-2];
	final int a1 = A[A.length-1];
        final double n = a0 + a1;
        if(n<=0) return true;
        double r= a1/n;
        if(r < ${minRatioSingleton} || r> (1.0 - ${minRatioSingleton})) return true;
        return false;
        })) {
        vcb.filter("HET_BAD_AD_RATIO");
        }

if(variant.getGenotypes().stream()
    .filter(G->G.hasAltAllele() && G.hasDP())
    .mapToInt(G->G.getDP())
    .allMatch(DP->DP < ${minDP})) {
        vcb.filter("LOW_DEPTH");
        }

if(variant.getGenotypes().stream()
    .filter(G->G.hasAltAllele() && G.hasDP())
    .mapToInt(G->G.getDP())
    .allMatch(DP->DP > ${maxDP})) {
        vcb.filter("HIGH_DEPTH");
        }

if(variant.getGenotypes().stream()
    .filter(G->G.hasAltAllele() && G.hasGQ())
    .mapToInt(G->G.getGQ())
    .allMatch(GQ->GQ < ${minGQ})) {
        vcb.filter("LOW_GQ");
        }

if(!variant.getContig().matches("(chr)?Y") && 
	${f_missing} >=0 && 
	variant.getNSamples()>=25 && 
	( variant.getGenotypes().stream().filter(G->G.isNoCall()).count() / (double) variant.getNSamples()) > ${f_missing}) {
        vcb.filter("HIGH_F_MISSING");
	}

if(${FS}>0 && variant.hasAttribute("FS") && variant.getAttributeAsDouble("FS",0) > ${FS} ) {
    vcb.filter("HIGH_FS");
    }


if(${QD}>0 && variant.hasAttribute("QD") && variant.getAttributeAsDouble("QD",10) < ${QD} ) {
    vcb.filter("LOW_QD");
    }


if(${SOR}>0 && variant.hasAttribute("SOR") && variant.getAttributeAsDouble("SOR",0) > ${SOR} ) {
    vcb.filter("HIGH_SOR");
    }

if(variant.hasAttribute("ReadPosRankSum") && variant.getAttributeAsDouble("ReadPosRankSum",0) < -8.0 ) {
    vcb.filter("LOW_ReadPosRankSum");
    }

if(variant.hasAttribute("MQ") && variant.getAttributeAsDouble("MQ",100) < 40.0 ) {
    vcb.filter("LOW_MQ");
    }

if(variant.hasAttribute("MQRankSum") && variant.getAttributeAsDouble("MQRankSum",0) < -12.5 ) {
    vcb.filter("LOW_MQRankSum");
    }


return vcb.make();
EOF

bcftools view  ${args1} "${vcf}" |\\
        awk '/^#CHROM/ {
                printf("##FILTER=<ID=LOW_MQRankSum,Description=\\"Custom FILTER inserted with VcfFilterJdk ${task.process}\\">\\n");
                printf("##FILTER=<ID=LOW_MQ,Description=\\"Custom FILTER inserted with VcfFilterJdk ${task.process}\\">\\n");
                printf("##FILTER=<ID=LOW_ReadPosRankSum,Description=\\"Custom FILTER inserted with VcfFilterJdk JVARKIT_FILTER_LOWQUAL\\">\\n");
                printf("##FILTER=<ID=HIGH_FS,Description=\\"Custom FILTER inserted with VcfFilterJdk JVARKIT_FILTER_LOWQUAL\\">\\n");
                printf("##FILTER=<ID=HIGH_SOR,Description=\\"Custom FILTER inserted with VcfFilterJdk JVARKIT_FILTER_LOWQUAL\\">\\n");
                printf("##FILTER=<ID=LOW_QD,Description=\\"Custom FILTER inserted with VcfFilterJdk JVARKIT_FILTER_LOWQUAL\\">\\n");
                printf("##FILTER=<ID=LOW_GQ,Description=\\"Custom FILTER inserted with VcfFilterJdk JVARKIT_FILTER_LOWQUAL\\">\\n");
                printf("##FILTER=<ID=LOW_DEPTH,Description=\\"Custom FILTER inserted with VcfFilterJdk JVARKIT_FILTER_LOWQUAL\\">\\n");
                printf("##FILTER=<ID=HIGH_DEPTH,Description=\\"Custom FILTER inserted with VcfFilterJdk JVARKIT_FILTER_LOWQUAL. High depth of samples having an alt allele DP>=${maxDP}\\">\\n");
                printf("##FILTER=<ID=HET_BAD_AD_RATIO,Description=\\"Custom FILTER inserted with VcfFilterJdk JVARKIT_FILTER_LOWQUAL\\">\\n");
                printf("##FILTER=<ID=HIGH_F_MISSING,Description=\\"Custom FILTER inserted with VcfFilterJdk JVARKIT_FILTER_LOWQUAL (N samples>25 && fraction imssing >= ${f_missing}).\\">\\n");
                }
                {
                print;
                }' |\\
	java -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP -jar ${jvarkitJar()} vcffilterjdk \\
            -f TMP/jeter.code |\\
	bcftools view ${args2}  -O z -o TMP/${prefix}.vcf.gz

	mv TMP/${prefix}.vcf.gz ./

cat << END_VERSIONS > versions.yml
"${task.process}":
	jvarkit: "\$(java -jar ${jvarkitJar()} --version)"
END_VERSIONS
	"""
stub:
def prefix  = task.ext.prefix?:"${meta.id}.lowqual"
"""
touch versions.yml ${prefix}.vcf.gz
"""
}
