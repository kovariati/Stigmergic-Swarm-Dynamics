import json
from pathlib import Path
R=Path(__file__).resolve().parents[1]
m=json.loads((R/'PROJECT_METADATA.json').read_text())
def write(p,s): (R/p).write_text(s,encoding='utf-8')
def dump(p,d): write(p,json.dumps(d,indent=2,ensure_ascii=False)+'\n')
t=m['title']; v=m['version']; n=m['name']; a=m['authors']; doi=m['software_doi']; article=m['article_doi']
# Before publication use an anonymous software record, not a fictional author.
software={'@context':'https://w3id.org/codemeta/3.1','@type':'SoftwareSourceCode','name':n,'description':m['description'],'version':v,'programmingLanguage':'Python','runtimePlatform':'CPython 3.13; Linux x86_64','keywords':m['keywords'],'referencePublication':{'@type':'ScholarlyArticle','name':t}}
art={'@context':'https://schema.org','@type':'ScholarlyArticle','name':t,'creativeWorkStatus':m['status'],'keywords':m['keywords']}
for k,val in [('codeRepository',m['repository_url']),('downloadUrl',m['release_url']),('license',m['license']),('identifier',doi)]:
 if val: software[k]=val
if article: art['identifier']=article; software['referencePublication']['identifier']=article
if a:
 people=[{'@type':'Person','givenName':x['given-names'],'familyName':x['family-names'],**({'identifier':x['orcid']} if x.get('orcid') else {})} for x in a]; software['author']=people
 # Software authorship need not equal article authorship. Article authors are maintained separately when confirmed.
 cff={'cff-version':'1.2.0','message':'Cite this software release; cite the associated article when published.','title':n,'type':'software','version':v,'authors':a}
 for k,val in [('doi',doi),('repository-code',m['repository_url']),('date-released',m['release_date'])]:
  if val: cff[k]=val
 if m.get('article_authors') and article:
  cff['preferred-citation']={'type':'article','title':t,'authors':m['article_authors'],'doi':article}
  if m.get('article_journal'): cff['preferred-citation']['journal']=m['article_journal']
 # JSON is a valid YAML representation of CFF.
 dump('CITATION.cff',cff)
else:
 (R/'CITATION.cff').unlink(missing_ok=True)
if m.get('article_authors'):
 art['author']=[{'@type':'Person','givenName':x['given-names'],'familyName':x['family-names'],**({'identifier':x['orcid']} if x.get('orcid') else {})} for x in m['article_authors']]
dump('codemeta.json',software); dump('ARTICLE_METADATA.json',art)
fields=[f'  title = {{{n}: reproduction materials}}',f'  version = {{{v}}}',f'  note = {{{m["status"]}}}']
if a: fields.append('  author = {'+' and '.join(x['family-names']+', '+x['given-names'] for x in a)+'}')
if doi: fields.append('  doi = {'+doi+'}')
if m['release_url']: fields.append('  url = {'+m['release_url']+'}')
write('CITATION.bib','@misc{stigmergic_swarm_dynamics_'+v.replace('.','_')+',\n'+',\n'.join(fields)+'\n}\n')
ris=['TY  - COMP','TI  - '+n+': reproduction materials','ET  - '+v,'N1  - '+m['status']]
for x in a: ris.append('AU  - '+x['family-names']+', '+x['given-names'])
if doi: ris.append('DO  - '+doi)
if m['release_url']: ris.append('UR  - '+m['release_url'])
write('CITATION.ris','\n'.join(ris+['ER  - ','']))
write('llms.txt',f'# {t}\n\n> {m["description"]}\n\nVersion: {v}; {m["status"]}.\n\n- README.md: scientific overview and limitations\n- README_RUNNING.md: experiment commands\n- REPRODUCTION_LEVELS.md: validation levels\n- DATA_AVAILABILITY.md: data and provenance\n- PROJECT_METADATA.json: canonical metadata\n\nSearch terms: '+ '; '.join(m['keywords'])+'\n')
