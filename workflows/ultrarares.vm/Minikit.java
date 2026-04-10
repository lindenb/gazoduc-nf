import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.ArrayList;
import java.util.List;
import java.util.stream.Collectors;

import org.apache.velocity.VelocityContext;
import org.apache.velocity.app.VelocityEngine;
import org.apache.velocity.context.Context;
import org.apache.velocity.runtime.RuntimeConstants;

import com.beust.jcommander.Parameter;
import com.beust.jcommander.Parameters;
import com.github.lindenb.jvarkit.io.FileHeader;
import com.github.lindenb.jvarkit.io.IOUtils;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.lang.CharSplitter;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.lang.StringUtils;

import htsjdk.samtools.SamFiles;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.reference.ReferenceSequenceFileFactory;
import htsjdk.samtools.util.IOUtil;



public class Minikit extends Launcher {
	private static final Logger LOG = Logger.of( Minikit.class);
	
	@Parameter(names={"-R","--reference"},description=INDEXED_FASTA_REFERENCE_DESCRIPTION)
	private Path fasta = null;
	@Parameter(names={"--templates"},description="Velocity template directory",required = true)
	private Path templateDirectory = null;
	@Parameter(names={"--outdir"},description="Output directory",required = true)
	private Path outputDirectory = null;
	@Parameter(names={"--force"},description="force overwrite")
	private boolean force_overwrite=false;

	public class Input {
		String srcSample;
		Path bam;
		Path bai;
		public Path fasta;
		public Path fai;
		public Path dict;
		String status;
		int index;

        public Path getFasta() {
            return fasta;
            }
        public Path getFai() {
            return fai;
            }

        public Path getDict() {
            return dict;
            }

		public String getSample() {
			return this.srcSample;
			}
		public String getLabel() {
			return getSample().replaceAll("[^A-Za-z0-9_]+", "_");
			}
        public String getTuple() {
            return "[[id:\""+getSample()+"\",status:\""+status+"\"] , file(\""+ bam.toString() +"\") , file(\""+bai.toString()+"\")]";
            }
		}
	
	private Path assertFileNotExists(final Path p) throws IOException {
		if(force_overwrite) return p;
		if(Files.exists(p)) throw new IOException("file exists: "+p);
		return p;
		}
	
	@Override
	public int doWork(final List<String> args) {
		try {
			final List<Input> bams = new ArrayList<>();
			Path input= Paths.get(oneAndOnlyOneFile(args));
			try(BufferedReader br= IOUtils.openPathForBufferedReading(input)) {
				String line = br.readLine();
				if(line==null) {
					LOG.error("Cannot read header of "+input);
					return -1;
					}
				final FileHeader fileHeader = new FileHeader(line,CharSplitter.forPath(input));
				fileHeader.assertColumnExists("bam");
				fileHeader.assertColumnExists("status");
				
				while((line=br.readLine())!=null) {
					FileHeader.RowMap row = fileHeader.toMap(line);
					final Input inputBam = new Input();
					inputBam.bam = Path.of(row.get("bam"));
					IOUtil.assertFileIsReadable(inputBam.bam);
					
					if(row.containsKey("bai") && !StringUtils.isBlank(row.get("bai"))) {
						inputBam.bai = Path.of(row.get("bai"));
					} else {
						inputBam.bai = SamFiles.findIndex(inputBam.bam);
					}
					IOUtil.assertFileIsReadable(inputBam.bai);
					
					if(row.containsKey("fasta") && !StringUtils.isBlank(row.get("fasta"))) {
						inputBam.fasta = Path.of(row.get("fasta"));
						}
					else
						{
						if(this.fasta==null) {
							LOG.error("undefined default --reference");
							return -1;
							}
						inputBam.fasta = this.fasta;
						}
					IOUtil.assertFileIsReadable(inputBam.fasta);
					
					if(row.containsKey("fai") && !StringUtils.isBlank(row.get("fai"))) {
						inputBam.fai = Path.of(row.get("fai"));
						}
					else
						{
						inputBam.fai = ReferenceSequenceFileFactory.getFastaIndexFileName(inputBam.fasta);
						}
					IOUtil.assertFileIsReadable(inputBam.fai);
					
					if(row.containsKey("dict") && !StringUtils.isBlank(row.get("dict"))) {
						inputBam.dict = Path.of(row.get("dict"));
						}
					else
						{
						inputBam.dict = ReferenceSequenceFileFactory.getDefaultDictionaryForReferenceSequence(inputBam.fasta);
						}
					IOUtil.assertFileIsReadable(inputBam.dict);
                    
					if(row.containsKey("sample") && !StringUtils.isBlank(row.get("sample"))) {
						inputBam.srcSample = row.get("sample");
						}
					else
						{
						inputBam.srcSample = SamReaderFactory.make()
							.getFileHeader(inputBam.bam)
							.getReadGroups()
							.stream()
							.map(RG->RG.getSample())
							.filter(S->!StringUtils.isBlank(S))
							.findFirst()
							.orElseThrow(()->new IllegalArgumentException("no read group found in bam"));
						}
					final Input dup = bams.stream().filter(B->B.srcSample.equals(inputBam.srcSample)).findAny().orElse(null);
					if(dup!=null) {
						LOG.error("duplicate sample "+dup.bam+" and "+inputBam.bam);
						return -1;
						}
					
					inputBam.status = row.get("status");
					if(!(inputBam.status.equals("case") || inputBam.status.equals("control"))) {
						LOG.error("bad status (case|control) in "+row);
						}
					inputBam.index = bams.size();
					bams.add(inputBam);
					}
				
				
				
				final List<Input> cases = bams.stream().filter(B->B.status.equals("case"))
						.collect(Collectors.toList());
				if(cases.isEmpty()) {
					LOG.error("no case");
					return -1;
					}
				final List<Input> controls = bams.stream().filter(B->B.status.equals("control"))
						.sorted((A,B)->A.srcSample.compareTo(B.srcSample))
						.collect(Collectors.toList());

                        
				if(controls.isEmpty()) {
					LOG.error("no control");
					return -1;
					}
                final List<Input> all_inputs = new ArrayList<>(cases);
                all_inputs.addAll(controls);
				
	            final List<String> references_files= new ArrayList<>(bams.stream()
                    .flatMap(B->Arrays.asList(B.fasta.toString(),B.fai.toString(),B.dict.toString()).stream())
                    .collect(Collectors.toSet()))
                    ;
	            final VelocityEngine ve = new VelocityEngine();
	            ve.setProperty(RuntimeConstants.RESOURCE_LOADER, "file");
	            ve.setProperty("file.resource.loader.class","org.apache.velocity.runtime.resource.loader.FileResourceLoader");
	            //ve.setProperty("file.resource.loader.path",Collections.singletonList(file.getParent()==null?new File("."):file.getParent()));
	            ve.setProperty("file.resource.loader.path", this.templateDirectory.toString());
	
                

                try(PrintWriter out = IOUtils.openPathForPrintWriter(assertFileNotExists(outputDirectory.resolve("nextflow.config")))) {
	            	final Context context = new VelocityContext();
                    context.put("base",templateDirectory.toRealPath().toString());
                    context.put("references",references_files );
	                final org.apache.velocity.Template template = ve.getTemplate("nextflow.config.vm");
	                template.merge( context, out);
	                out.flush();
	                }


	            try(PrintWriter out = IOUtils.openPathForPrintWriter(assertFileNotExists(outputDirectory.resolve("main.nf")))) {
	            	final Context context = new VelocityContext();
	            	context.put("first",  all_inputs.get(0));
                    context.put("base",templateDirectory.toRealPath().toString());
                    context.put("references",references_files);
	                final org.apache.velocity.Template template = ve.getTemplate("main.nf.vm");
	                template.merge( context, out);
	                out.flush();
	                }
	               
	            for(int i=0;i< all_inputs.size();i++) {
	            	final Input ith_input = all_inputs.get(i);
		            try(PrintWriter out = IOUtils.openPathForPrintWriter(assertFileNotExists(outputDirectory.resolve("sub."+ith_input.getLabel()+".nf")))) {
		            	final Context context = new VelocityContext();
		            	 context.put("sample", ith_input);
                         context.put("level", i);
                         context.put("base",templateDirectory.toRealPath().toString());
		            	 if(i+1< controls.size()) {
		            		 context.put("next", all_inputs.get(i+1));
		            	 	}
		            	
		                final org.apache.velocity.Template template = ve.getTemplate("sub.nf.vm");
		                template.merge( context, out);
		                out.flush();
		                }
	            	}
	
				}
			return 0;
			}
		catch(final Throwable err) {
			LOG.error(err);
			return -1;
			}
		
		}
	
	public static void main(final String[] args) {
		new Minikit().instanceMainWithExit(args);
		}
}
