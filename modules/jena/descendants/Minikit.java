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
import java.util.*;
import java.util.stream.*;
import java.io.*;
import java.nio.file.Files;
import java.nio.file.Paths;

import org.apache.jena.query.*;
import org.apache.jena.tdb1.*;
import org.apache.jena.tdb2.*;
import org.apache.jena.rdf.model.*;
import org.apache.jena.riot.*;
import org.apache.jena.vocabulary.*;


public class Minikit
	{

	private Stream<Statement> query(final Model model,final Resource subject,final Property prop,final RDFNode obj) {
		final List<Statement> L=new ArrayList<>();
		final StmtIterator r = model.listStatements(subject,prop,obj);
		while(r.hasNext()) {
			final Statement stmt = r.next();
			L.add(stmt);
			}
		r.close();
		return L.stream();
		}
	
	private Resource getType(final Model model,final Resource root) {
		return query(model,root,RDF.type,null)
			.filter(S->S.getObject().isResource())
			.map(R->R.getObject().asResource())
			.findFirst()
			.orElse(null);
		}

	private String getLabel(final Model model,final Resource root) {
		return query(model,root,RDFS.label,null)
			.filter(S->S.getObject().isLiteral())
			.map(R->R.getObject().asLiteral())
			//.filter(L->L.getLanguage()==null || L.getLanguage().isEmpty())
			.map(L->L.getString())
			.findFirst()
			.orElse(root.toString());
		}
	
	private Set<Resource> scanSubClassOf(final Model model,final Resource root) {
		return query(model,null,RDFS.subClassOf,root)
			.filter(S->!S.getSubject().isAnon())
			.map(S->S.getSubject())
			.collect(Collectors.toSet());
		}
	
	private Set<Resource> sanSomeValuesFrom(final Model model,final Resource root) {
		StmtIterator r=model.listStatements(null, OWL.someValuesFrom, root);
		Resource root2=null;
		while(r.hasNext()) {
			Statement stmt = r.next();
			Resource rdf_type = getType(model,stmt.getSubject());
			if(!OWL.Restriction.equals(rdf_type)) continue;

		
			query(model,stmt.getSubject(),OWL.onProperty,null)
				.map(S->S.getObject())
				.forEach(P->System.err.println("on prop "+P));
			
			root2=stmt.getSubject();
			break;
			}
		r.close();
		
		if(root2==null) return Collections.emptySet();
		return scanSubClassOf(model,root2);
		}

	private static String resolvePrefix(String uri) {
		if(uri.startsWith("obo:")) return "http://purl.obolibrary.org/obo/"+uri.substring(4);
		return uri;
		}

	private void instanceMainWithExit(final List<String> args) {
		Dataset dataset = null;
		Model model =null;
		boolean with_header=true;
        try {
        	final Set<Resource> remains = new HashSet<>();
        	final Set<Resource> processed = new HashSet<>();
        	int optind=0;
        	while(optind < args.size()) {
        		final String arg = args.get(optind);
        		if(arg.equals("--root") || arg.equals("-r")) {
        			++optind;
        			final String v= resolvePrefix(args.get(optind));
        			// "http://purl.obolibrary.org/obo/MONDO_0005267"
        			remains.add(ResourceFactory.createResource(v));
        			
        			}
				else if(arg.equals("--no-header")) {
					with_header = false;
					}
        		else if(arg.equals("--roots") || arg.equals("-f")) {
        			++optind;
        			final String v= args.get(optind);
        			
        			Files.readAllLines(Paths.get(v))
        				.stream()
        				.filter(L->!(L.trim().isEmpty() || L.startsWith("#")))
					.map(L->resolvePrefix(L))
        				.map(L->ResourceFactory.createResource(L))
        				.forEach(R->remains.add(R));
        			
        			}
        		else if(arg.equals("--")) {
        			++optind;
        			break;
        			}
        		else  if(arg.startsWith("-")) {
        			System.err.println("Unknown option "+arg);
            		System.exit(-1);
        			}
        		else
        			{
        			break;
        			}
				++optind;
        		}
        	if(remains.isEmpty()) {
        		System.err.println("No root node defined");
        		System.exit(-1);
        		}
        	if(optind+1!=args.size()) {
        		System.err.println("Illegal Number of arguments");
        		System.exit(-1);
        		}
        	final String inputStr = args.get(optind);
        	final File inputFile = new File(inputStr);
        	if(!inputFile.exists()) {
        		System.err.println("File not found "+inputFile);
        		System.exit(-1);
        		}
        	else if(inputFile.isDirectory()) {
        		final File f1 = new File(inputFile,"prefixes.dat");
        		if(f1.exists() && f1.isFile()) {
        			dataset = TDB1Factory.createDataset(inputStr) ;
        			}
        		else
        			{
        			dataset = TDB2Factory.connectDataset(inputStr) ;
        			}
        		if(dataset==null) {
            		System.err.println("DataSet was not open "+inputFile);
            		System.exit(-1);
            		}
            	dataset.begin(ReadWrite.READ);
            	if(dataset.isEmpty()) {
            		System.err.println("WARN empty dataset "+inputFile);
            		}
            	
	        	
	        		{
	    			final Iterator<String> it = dataset.listNames(); 
	    			while(it.hasNext())
	    				{
	    				System.err.println("[INFO] name in dataset :"+it.next());
	    				}
	    			}
	    			
	    			{
	    			final Iterator<Resource> it = dataset.listModelNames(); 
	    			while(it.hasNext())
	    				{
	    				System.err.println("[INFO] model name in dataset :"+it.next());
	    				}
	    			}
	    			model = dataset.getDefaultModel();
	        		System.err.println("[INFO] model size "+model.size());
        		}
        	else {
        		System.err.println("[INFO]todo not a Dataset input");
        		System.exit(-1);
        	}
        	
        	if(model==null) {
        		System.err.println("Model was not open "+inputFile);
        		System.exit(-1);
        		}
			
		System.err.println("number of roots N="+remains.size());
		while(!remains.isEmpty()) {
			final Resource r = remains.iterator().next();

			remains.remove(r);
			processed.add(r);

			System.err.println("current resource is <"+r+">  "+getLabel(model,r)+" N="+remains.size());

			Set<Resource> found = scanSubClassOf(model,r);
			found.removeAll(processed);
			remains.addAll(found);
			
			found = sanSomeValuesFrom(model,r);
			found.removeAll(processed);
			remains.addAll(found);
			}
		if(with_header) {
			System.out.println("uri\tlabel");
			}
		for(Resource r: processed) {
			System.out.print(r);
			System.out.print("\t");
			System.out.print(getLabel(model, r));
			System.out.println();
			}
        }
    catch(Throwable err) {
        err.printStackTrace();
        System.exit(-1);
        }
     finally {
     	if(dataset!=null) try { dataset.commit(); } catch(Throwable err2) {}
     	if(dataset!=null) try { dataset.end(); } catch(Throwable err2) {}
     	if(dataset!=null) try { dataset.close(); } catch(Throwable err2) {}
     	if(dataset==null && model!=null) try { model.close(); } catch(Throwable err2) {}
     	}
	}
	
	public static void main(final String[] args) throws Throwable {
		new Minikit().instanceMainWithExit(Arrays.asList(args));
		}	
	}
