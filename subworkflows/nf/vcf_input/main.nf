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
include { isBlank                    }  from '../../../modules/utils/functions.nf'
include { parseBoolean               }  from '../../../modules/utils/functions.nf'
include { assertKeyExistsAndNotEmpty }  from '../../../modules/utils/functions.nf'
include { assertKeyMatchRegex        }  from '../../../modules/utils/functions.nf'
include { removeCommonSuffixes       }  from '../../../modules/utils/functions.nf'
include { htslibSplitIndex           }  from '../../../modules/utils/functions.nf'



workflow VCF_INPUT {
take:
    metadata
main:
    versions = channel.empty()

    if(metadata.path==null || isBlank(metadata.path)) {
        log.warn("VCF_INPUT : undefined path")
        }

    if(metadata.require_index==null) {
        log.warn("VCF_INPUT : undefined require_index")
        }

    if(isBlank(metadata.arg_name) || isBlank(metadata.arg_name) ) {
        log.warn("VCF_INPUT : undefined arg_name")
        }
    if(metadata.required==null) {
        log.warn("VCF_INPUT : undefined required")
        }
    if(metadata.unique==null) {
        log.warn("VCF_INPUT : undefined unique")
        }

    ch1 = channel.empty()

    if(metadata.path==null) {
            exit(-1,"VCF_INPUT.meta.path is missing for ${metadata.arg_name?:"option"}");
            }
    else if((metadata.path.endsWith(".tbi")  ||  metadata.path.endsWith(".csi")) && htslibSplitIndex(metadata.path).size()==2) {
            ch1 =  channel.of(metadata.path)
                    .map{f->htslibSplitIndex(f)}
                    .map{row->[vcf:row[0],index:row[1]]}
            }
    else if(metadata.path.endsWith(".vcf") || 
            metadata.path.endsWith(".vcf.gz")  ||
            metadata.path.endsWith(".vcf.bgz")  || 
            metadata.path.endsWith(".bcf") ) {
            ch1 = channel.of(metadata.path)
                .map{f->[vcf:f]}
            }
     else if(metadata.path.endsWith(".list") || metadata.path.endsWith(".txt")) {
            ch1 = channel.fromPath(metadata.path)
                .splitText()
                .map{line->line.trim()}
                .filter{line->!isBlank(line) || line.startsWith("#")}
		        .map{line->[vcf:line]}
            }
    else if(metadata.path.endsWith(".json")) {
            ch1 = channel.fromPath(metadata.path)
                .splitJson()
            }
    else if(metadata.path.endsWith(".csv")) {
            ch1 = channel.fromPath(metadata.path)
                .splitCsv(header:true,sep:',')
            }
    else if(metadata.path.endsWith(".tsv")) {
            ch1 = channel.fromPath(metadata.path)
                .splitCsv(header:true,sep:'\t')
            }
    else
            {
            throw new IllegalArgumentException("Undefined suffix for VCF: ${metadata.path}");
            }

    ch1 = ch1
            .map{row->assertKeyExistsAndNotEmpty(row,"vcf")}
            .map{row->assertKeyMatchRegex(row,"vcf",".*\\.(vcf|vcf\\.gz|bcf)")}



    if(metadata.require_index==null || parseBoolean(metadata.require_index)) {
        ch1 = ch1
            .map{row->
                if(row.vcf.endsWith(".vcf")) exit(-1,"vcf fmust have suffix .vcf.gz or .bcf: ${row}");
                return row;
                }
            .map{row->
                if(isBlank(row.index)) {
                    if(row.vcf.endsWith(".vcf.gz")) return row.plus(index: row.vcf+".tbi");
                    return row.plus(index: row.vcf+".csi");
                    }
                return row;
                }
        }



    if(metadata.required==null || parseBoolean(metadata.required?:true)) {
        ch1.count()
            .filter{c->c==0}
            .map{c->
                def msg = "Expected at least one VCF for ${metadata.arg_name} but got N=${c}.";
                log.error(msg);
                exit(-1,msg);
                }
        }


    if(metadata.unique==null || parseBoolean(metadata.unique?:false)) {
        ch1.count()
            .filter{c->c > 1}
            .map{c->
                def msg = "Expected only one VCF for ${metadata.arg_name} but got N=${c}.";
                log.error(msg);
                exit(-1,msg);
                }
        }
    
    if(metadata.require_index==null || parseBoolean(metadata.require_index)) {
        ch1 = ch1.map{row->[
            row.plus([id: removeCommonSuffixes(file(row.vcf).name)]).findAll{k,_v->!k.matches("(vcf|index)")},
            file(row.vcf),
            file(row.index)
            ]}
        otherwise_ch = channel.of([[id:"no_vcf"],[],[]])
        }
    else
        {
        ch1 = ch1.map{row->[
            row.plus([id: removeCommonSuffixes(file(row.vcf).name)]).findAll{k,_v->!k.matches("(vcf|index)")},
            file(row.vcf)
            ]}
        otherwise_ch = channel.of([[id:"no_vcf"],[]])
        }

    if(metadata.unique!=null &&  parseBoolean(metadata.unique?:false)) {
        ch1  = ch1.toSortedList().map{array->array[0]}
        }

emit:
    versions = versions
    vcf = ch1
}
