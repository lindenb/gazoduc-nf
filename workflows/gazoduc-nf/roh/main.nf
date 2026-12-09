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

include { runOnComplete                            } from '../../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../../modules/utils/functions.nf'
include { makeKey                                  } from '../../../modules/utils/functions.nf'
include { isBlank                                  } from '../../../modules/utils/functions.nf'
include { VCF_INPUT                                } from '../../../subworkflows/nf/vcf_input'
include { PREPARE_ONE_REFERENCE                    } from '../../../subworkflows/samtools/prepare.one.ref2'
include { VCF_TO_CONTIGS                           } from '../../../subworkflows/bcftools/vcf2contigs'
include { ZIP                                      } from '../../../modules/utils/zip'
include { MULTIQC                                  } from '../../../modules/multiqc'
include { COMPILE_VERSIONS                         } from '../../../modules/versions'
include { DICT_TO_BED                              } from '../../../modules/jvarkit/dict2bed'
include { FAI_TO_BUILD                             } from '../../../modules/samtools/fai2build'
include { BCFTOOLS_ROH                             } from '../../../modules/bcftools/roh'
include { VCF_TO_BED as  VCF_TO_BED1               } from '../../../modules/bcftools/vcf2bed'
include { VCF_TO_BED as  VCF_TO_BED_GNOMAD         } from '../../../modules/bcftools/vcf2bed'
include { BED_TO_SVG                               } from '../../../modules/gazoduc-nf/jvarkit/bed2svg'

workflow {
	versions = channel.empty()
	_multiqc = channel.empty()
	metadata = [id:"roh"]

	if(params.vcf==null) {
		exit(-1,"--vcf missing")
		}
	if(params.fasta==null) {
		exit(-1,"--fasta missing")
		}

  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
			metadata.plus([
                with_scatter:false,
                with_bed:false
                ]),
			channel.of(params.fasta).map{f->file(f)}.map{f->[[id:f.baseName],f]}
			)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)


    PREPARE_ONE_REFERENCE.out.dict.view()

    /** download genetic map */
    DOWNLOAD_GENETIC_MAPS(PREPARE_ONE_REFERENCE.out.dict)
    genetic_map_ch = DOWNLOAD_GENETIC_MAPS.out.genetic_maps
        .flatMap{_meta,files->files}
        .map{f->[[id:"${f.toRealPath()}".md5(),contig:f.name.split("_")[2] ],f]}


   /***************************************************
   *
   * VCF_INPUT
   *
   */
	VCF_INPUT(metadata.plus([
			path: params.vcf,
			arg_name: "vcf",
			require_index : true,
			required: true,
			unique : false
			]))
	versions = versions.mix(VCF_INPUT.out.versions)
	
    VCF_TO_BED1(VCF_INPUT.out.vcf)
    versions = versions.mix(VCF_TO_BED1.out.versions)

    /* combine vcf with genetic map */
    vcf_gm_ch = VCF_TO_BED1.out.bed
        .join(VCF_INPUT.out.vcf)
        .splitCsv(header:false,sep:'\t')
        .map{meta,row,vcf,tbi->[meta.plus(contig:"${row[0]}"),vcf,tbi]}
        .filter{meta,_vcf,_tbi->meta.contig.matches("(chr)?[0-9]+")} //remove sexual chrom
        .combine(genetic_map_ch)
        .filter{meta1,_vcf,_tbi,meta2,_gm-> "${meta1.contig}" == "${meta2.contig}"}
        .unique()



    gnomad_ch =   channel.of([[id:"gnomad"],file("${params.gnomad}"),file("${params.gnomad}.tbi")])

    VCF_TO_BED_GNOMAD(gnomad_ch)
    versions = versions.mix(VCF_TO_BED_GNOMAD.out.versions)

    gnomad_ch = VCF_TO_BED_GNOMAD.out.bed
        .join(gnomad_ch)
        .splitCsv(sep:'\t',header:false)
        .map{meta,row,vcf,tbi->[meta.plus(contig:"${row[0]}"),vcf,tbi]}
        .combine(vcf_gm_ch.map{meta1,_vcf,_tbi,_meta2,_gm->[meta1]})
        .filter{meta1,_vcf,_tbi,meta2->  "${meta1.contig}" == "${meta2.contig}" }
        .map{meta,vcf,tbi,_meta2->[meta,vcf,tbi]}
        .unique()

    MAKE_GNOMAD_AF(gnomad_ch)

    vcf_gm_gnomad_ch = vcf_gm_ch
        .combine(MAKE_GNOMAD_AF.out.tab)
        .filter{meta1,_vcf,_tbi,meta2,_gm,meta3,_tabix,_tabixidx->"${meta1.contig}"=="${meta2.contig}" && "${meta1.contig}"=="${meta3.contig}"}
        .multiMap{meta1,vcf,tbi,meta2,gm,meta3,tabix,tabixidx->
            vcf: [meta1,vcf,tbi]
            af:  [meta3,tabix,tabixidx]
            gm : [meta2,gm]
            }


    BCFTOOLS_ROH(
        vcf_gm_gnomad_ch.vcf,
        vcf_gm_gnomad_ch.af,
        [[id:"no_estimate_af"],[],[]],
        vcf_gm_gnomad_ch.gm,
        [[id:"no_samples"],[]],
        [[id:"no_region"],[]]
        )
    versions = versions.mix(BCFTOOLS_ROH.out.versions)
    
    CONCAT_ROH(
        BCFTOOLS_ROH.out.regions
        .map{_meta,f->f}
        .collect()
        .map{array->[[id:"roh"],array.sort()]}
        )
    versions = versions.mix(CONCAT_ROH.out.versions)

    BED_TO_SVG(
        PREPARE_ONE_REFERENCE.out.dict,
        [[id:"nocytoband"],[]],
        CONCAT_ROH.out.bed
        )   
     versions = versions.mix(BED_TO_SVG.out.versions)
   
    
    runOnComplete(workflow)
}

/**

```
pos	chr	cM
15287922	22	1.457757
16370978	22	1.585395
16372046	22	1.585931
16373044	22	1.586426
16373740	22	1.586781
16374612	22	1.587307
16374641	22	1.587384
16374814	22	1.58785
```


$ wget -qO - "https://webdata.illumina.com/downloads/software/dragen/resource-files/genetic_maps-hg38-2.0.tar" | tar tvfzO -
drwx------ ihurst/forest_users 0 2023-06-16 21:09 ./
drwxrwxr-x ihurst/forest_users 0 2023-06-16 21:09 ./genetic_maps-hg38-2.0/
-rw-r--r-- ihurst/forest_users 1770680 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr1.gmap.gz
-rw-r--r-- ihurst/forest_users 1241627 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr10.gmap.gz
-rw-r--r-- ihurst/forest_users 1160580 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr11.gmap.gz
-rw-r--r-- ihurst/forest_users 1150001 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr12.gmap.gz
-rw-r--r-- ihurst/forest_users  938850 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr13.gmap.gz
-rw-r--r-- ihurst/forest_users  747750 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr14.gmap.gz
-rw-r--r-- ihurst/forest_users  653222 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr15.gmap.gz
-rw-r--r-- ihurst/forest_users  655996 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr16.gmap.gz
-rw-r--r-- ihurst/forest_users  527635 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr17.gmap.gz
-rw-r--r-- ihurst/forest_users  708078 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr18.gmap.gz
-rw-r--r-- ihurst/forest_users  335649 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr19.gmap.gz
-rw-r--r-- ihurst/forest_users 1966722 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr2.gmap.gz
-rw-r--r-- ihurst/forest_users  576255 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr20.gmap.gz
-rw-r--r-- ihurst/forest_users  313466 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr21.gmap.gz
-rw-r--r-- ihurst/forest_users  317072 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr22.gmap.gz
-rw-r--r-- ihurst/forest_users 1541312 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr3.gmap.gz
-rw-r--r-- ihurst/forest_users 1460565 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr4.gmap.gz
-rw-r--r-- ihurst/forest_users 1482764 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr5.gmap.gz
-rw-r--r-- ihurst/forest_users 1587399 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr6.gmap.gz
-rw-r--r-- ihurst/forest_users 1269286 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr7.gmap.gz
-rw-r--r-- ihurst/forest_users 1297065 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr8.gmap.gz
-rw-r--r-- ihurst/forest_users 1084486 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chr9.gmap.gz
-rw-r--r-- ihurst/forest_users  635551 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chrX_nonpar.gmap.gz
-rw-r--r-- ihurst/forest_users   10448 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chrX_par1.gmap.gz
-rw-r--r-- ihurst/forest_users    1284 2023-06-16 21:09 ./genetic_maps-hg38-2.0/chrX_par2.gmap.gz
-rw-r--r-- ihurst/forest_users    1435 2023-06-16 21:09 ./genetic_maps-hg38-2.0/genetic_maps.hg38.config.v2.0.txt
-rw-r--r-- ihurst/forest_users    1313 2023-06-16 21:09 ./genetic_maps-hg38-2.0/md5sum
-rw-rw-r-- ihurst/forest_users       0 2023-06-16 21:09 ./genetic_maps-hg38-2.0/info.json

*/
process DOWNLOAD_GENETIC_MAPS {
tag "${meta.id}"
label "process_single"
afterScript "rm -rf TMP"
input:
    tuple val(meta),file(fai)
output:
    //tuple val(meta),path("genetic_map_\\{CHROM\\}_*.txt"),emit:genetic_map
    tuple val(meta),path("genetic_map_*.txt",arity: '1..*'),emit:genetic_maps
    path("versions.yml"),emit:versions
script:
    def chr_prefix = (meta.chr_prefix!=null && (meta.chr_prefix as boolean)==true?"chr":"")
    def url_hg38= "https://storage.googleapis.com/broad-alkesgroup-public/Eagle/downloads/tables/genetic_map_hg38_withX.txt.gz"
    def url_hg19= "https://ngs.sanger.ac.uk/production/samtools/genetic-map.tgz"
if(meta.ucsc_name=="hg38")
"""
mkdir -p TMP


curl -L  "${url_hg38}" |\\
    gunzip -c |\\
    awk 'BEGIN {
        prev="";
        prefix="${chr_prefix}";
        }
    
    (\$1=="chr") {
        f="nil";
        next;
        }
    
        {
        if(\$1!=prev) {
            close(f);
            prev=\$1;
            C=\$1;
            if(C=="23") C="X";
            f=sprintf("genetic_map_%s%s_combined_b38.txt",prefix,C);
            print("position COMBINED_rate(cM/Mb) Genetic_Map(cM)") > f;
            }
        printf("%s %s %s\\n",\$2,\$3,\$4)>> f;
        }'

# touch "genetic_map_{CHROM}_combined_b38.txt"

cat << '__EOF__' > versions.yml
${task.process}:
    url: ${url_hg38}
__EOF__
"""

else if(meta.ucsc_name=="hg19")
"""
mkdir -p TMP
wget -O TMP/jeter.tar.gz "${url_hg19}"

for C in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22
do
    TMP/genetic-map/genetic_map_chr\${C}_combined_b37.txt
done


cat << '__EOF__' > versions.yml
${task.process}:
    url: ${url_hg19}
__EOF__
"""
}


process MAKE_GNOMAD_AF {
tag "${meta.id}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"

input:
    tuple val(meta),path(vcf),path(tbi)
output:
    tuple val(meta),path("*.tab.gz"),path("*.tab.gz.tbi"),emit:tab
    path("versions.yml"),emit:versions
script:
    def contig = meta.contig?:"zzzz"
    def tag="AF_nfe"
    def prefix = "${meta.id}.${contig}.${tag}"
"""
bcftools query \\
    -i '${tag}>=0.0' \\
    -f '%CHROM\t%POS\t%REF,%ALT\t%${tag}\\n' \\
    ${contig?"--regions \"${contig}\"":""} \\
    "${vcf}" |\\
    bgzip -c > ${prefix}.tab.gz

tabix -f -s1 -b2 -e2 ${prefix}.tab.gz

touch versions.yml
"""
}

/**

# This file was produced by: bcftools roh(1.25+htslib-1.25)
# The command line was: bcftools roh --regions chrX --threads 1 --genetic-map genetic_map_chrX_combined_b38.txt --AF-file gnomad.chrX.AF_nfe.tab.gz -O r -o TMP/jeter.tsv SAMPLE_NAME.hard-filtered.vcf.gz
#
# RG    [2]Sample       [3]Chromosome   [4]Start        [5]End  [6]Length (bp)  [7]Number of markers    [8]Quality (average fwd-bwd phred score)
RG      SAMPLE_NAME     chrX    10112   247831  237720  211     87.5
RG      SAMPLE_NAME     chrX    479323  485608  6286    43      59.9

*/
process CONCAT_ROH {
tag "${meta.id}"
label "process_single"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"

input:
    tuple val(meta),path(files)
output:
    tuple val(meta),path("*.bed"),emit:bed
    path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:"${meta.id}"
"""
mkdir -p TMP
cat << EOF > TMP/jeter.list
${files.join("\n")}
EOF

echo '#chrom\tstart\tend\tlength\tsample\tn_variants\tscore' > TMP/jeter.tsv

xargs -a TMP/jeter.list -n 10 cat |\\
    awk -F '\t' '/^#/ {next} {printf("%s\t%s\t%s\t%s\t%s\t%s\t%s\\n",\$3,\$4,\$5,\$6,\$2,\$7,\$8);}' |\\
    sort -t '\t' -T TMP -k4,4n -k5,5 >> TMP/jeter.tsv

mv TMP/jeter.tsv ${prefix}.bed

touch versions.yml
"""
}
