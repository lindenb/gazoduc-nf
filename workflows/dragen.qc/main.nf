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
nextflow.enable.dsl=2


include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { DRAGEN_OUTPUT_DIRECTORY                  } from '../../modules/dragen/output.directory'
include { GHOSTSCRIPT_MERGE                        } from '../../modules/gs/merge'

workflow {
    versions = channel.empty()
    
    def metadata= [
        id: "dragenqc"
        ]
    if(params.samplesheet==null) {
        exit(-1,"undefined --samplesheet")
        }
    ch1 = channel.fromPath("${params.samplesheet}")
        .splitCsv(sep:',',header:true)
        .map{row->
            if(isBlank(row.directory))  exit(-1,"bad directory in ${row}");
            def f=file("${row.directory}")
            if(!f.exists()) exit(-1," file doesn't exist in ${f}");
            if(!f.isDirectory()) {
                if(f.isFile()) {
                    f= f.getParent();
                    }
                else
                    {
                    exit(-1," bad file type ${f}");
                    }
                }
            def group_id = "${row.group?:"all"}"
            def row_id = "${row.id?:"${f.toRealPath().toString().md5()}"}"
            return [
                row.plus([id:"${row_id}",group:"${group_id}"]).findAll{k,_v->!k.matches("(directory)")},
                f
                ]
            }
    DRAGEN_OUTPUT_DIRECTORY(ch1)
    versions = versions.mix(DRAGEN_OUTPUT_DIRECTORY.out.versions)

    ch2 = DRAGEN_OUTPUT_DIRECTORY.out.table
        .splitCsv(sep:'\t',header:true)

    

    metrics1_ch= channel.of(
        [
        key_name: "wgs_coverage_metrics_csv",
        key_column:2,
        value_column:3,
        xlab:"",
        ylab:""
        ],
        [
        key_name: "roh_metrics_csv",
        key_column:2,
        value_column:3,
         xlab:"",
        ylab:""
        ]
    )

 

    BOXPLOT(
        ch2.combine(metrics1_ch)
            .filter{_meta1, meta2,config-> !isBlank(meta2["${config.key_name}"])}
            .map{meta1,meta2,config-> [meta1,file("${meta2["${config.key_name}"]}"),config]}
            .splitCsv(sep:',',header:false)
           
            .map{meta1,row,config->[
                meta1.plus(config),
                row[(config.key_column as int)],
                row[(config.value_column as int)]
                ]}
            .map{meta,key,value->[[group:"${meta.group?:"other"}",title:"${key}",xlab:"${meta.xlab}",ylab:"${meta.ylab}"],value]}
            .filter{_meta,value->value.isNumber()}
            .map{meta,value->[meta,(value as double)]}  
            .groupTuple()
            .map{meta,array->[meta,array.sort()]}
            .map{meta,array->[[title:meta.title,xlab:"${meta.xlab}",ylab:"${meta.ylab}"],[meta.group,array]]}
            .groupTuple()
            .map{meta,array->[meta,array.sort()]}
            .view()
            
        )
    
    GHOSTSCRIPT_MERGE(
        BOXPLOT.out.pdf
                .map{_meta,f->f}
                .collect()
                .map{array->[metadata,array.sort()]}
        )
    versions = versions.mix(GHOSTSCRIPT_MERGE.out.versions)

    runOnComplete(workflow)
    }

process BOXPLOT {
tag "${meta.title}"
label "process_single"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
    tuple val(meta),val(data_array)
output:
    tuple val(meta),path("*.pdf"),emit:pdf
script:
    def prefix= "${meta.title.replaceAll("[^A-Za-z0-9_]+","_")}.${meta.title.md5()}"
"""

cat << 'EOF' | R --no-save
T1 <- list(${data_array.sort{A,B->A[0]<=>B[0]}.collect{key,values->"`${key}`=c(${values.join(",")})"}.join(",")})
# min/max in list
M <- max(unlist(T1)) 
m <- min(unlist(T1))
# distance
L <- (M-m)
M <- M+L*0.05
m <- 0



pdf("${prefix}.pdf", width=${3*data_array.size()}, height=3)
boxplot(T1,
    main="${meta.title}",
    xlab="${meta.xlab}",
    ylab="${meta.ylab}",
    sub="${meta.sub?:""}",
    ylim=c(min(0,m),M)
    )
dev.off()
EOF
""" 
}