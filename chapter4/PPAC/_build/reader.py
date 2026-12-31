
from pathlib import Path
import os
import base64,html,re,json,sys,subprocess,nbformat as nb
from nbconvert.filters import markdown2html
from bs4 import BeautifulSoup as Soup
from pygments import highlight
from pygments.lexers import PythonLexer
from pygments.formatters import HtmlFormatter
here=Path(__file__).resolve().parent
os.chdir(here)
base=Path(os.environ['KATEX_DIST']) if 'KATEX_DIST' in os.environ else Path(
    subprocess.check_output(['node','-p',"require('node:path').dirname(require.resolve('katex'))"],text=True).strip())
def uri(data,mime):return 'data:'+mime+';base64,'+data.replace('\n','')
def embed(m):
    name=m[1]
    return 'src:url('+uri(base64.b64encode((base/name).read_bytes()).decode(),'font/woff2')+') format("woff2")'
css=re.sub(r'src:url\((fonts/[\w-]+\.woff2)\)[^}]+',embed,(base/'katex.min.css').read_text())
formatter=HtmlFormatter(cssclass="pycell",style='friendly')
css+=formatter.get_style_defs('.pycell')+Path('theme.css').read_text()
book=nb.read(here.parent / 'Delay_Line_PPAC.ipynb',4)
esc=html.escape
eq=[]
def add_eq(m):
    eq.append([(m[1] or m[2]).strip(),bool(m[1])])
    return 'EQLATEX%04dEND'%len(eq)
def md(src):
    t=re.sub(r'\$\$([\s\S]*?)\$\$|\$([^\n$]+)\$',add_eq,src)
    a=markdown2html(t)
    a=re.sub(r'<a class="anchor-link".*?</a>', '', a)
    a=re.sub(r'<p>图 (\d+)　',r'<p class="caption"><b>图 \1</b>',a)
    a=a.replace('<p>读图　','<p class="caption"><b>读图</b>')
    return a.replace('<table>','<div class="tbl"><table>').replace('</table>','</table></div>')
def figure(encoded,alt,mime='image/png'):
    return '<img loading="lazy" alt="'+esc(alt)+'" src="'+uri(encoded,mime)+'">'
nav=[]
blocks=[]
i=0
prev=''
cs=[]
for c in book.cells:
    s=c.source
    if c.cell_type=='markdown':
        if s.startswith('## '):
            blocks.extend(cs)
            cs=[]
            i+=1
            name=s.splitlines()[0][3:].strip()
            num,title=name.split('　',1)
            short={1:'电离、倍增与漂移',2:'分条阴极上的感应电流',3:'条电荷与位置插值',4:'BigRIPS 的延迟线 PPAC',5:'气隙与感应宽度',6:'单次入射的条电流',7:'延迟线两端的波形',8:'实际延迟线与标定',9:'均匀照射、斜率与分辨',10:'多狭缝 mask 与条内扫描',11:'气隙、条距与定时'}
            nav.append(f'<a href="#unit{i}"><b>{num[-1] if num.startswith("附录") else num}</b><span>{short.get(i,title)}</span></a>')
            blocks.append(f'<section id="unit{i}"><h2><span>{num}</span>{title}</h2>')
            s=s.split('\n',1)[1]
        if s.startswith('# '):
            head,sub,s=s.split('\n\n',2)
            blocks.append('<header>'+md(head)+'<div class="subtitle">'+esc(sub)+'</div></header>')
        blocks.append(md(s))
    else:

        cap=c.metadata.title
        diagnostics=[]
        for o in c.outputs:
            d=o.get('data',{})
            if 'image/svg+xml' in d:blocks.append(f'<figure id="fig-{c.id}">'+figure(base64.b64encode(d['image/svg+xml'].encode()).decode(),cap,'image/svg+xml')+'</figure>')
            elif 'image/png' in d:blocks.append('<figure>'+figure(d['image/png'],cap)+'</figure>')
            elif 'text/markdown' in d:
                show=c.metadata.get('show_measurement_table') or not c.metadata.get('fold_diagnostics')
                (blocks if show else diagnostics).append(md(d['text/markdown']))
            elif 'text' in o:
                (diagnostics if c.metadata.get('fold_diagnostics') else blocks).append('<div class="stdout">'+esc(o.text.strip())+'</div>')
            else:raise ValueError((c.id,list(d)))
        cs.append(f'<details><summary><span class="tag">代码 {c.execution_count:02d}</span>　{esc(cap)}</summary>'
                  + ''.join(diagnostics) + highlight(s,PythonLexer(),formatter) + '</details>')
blocks.extend(cs)
s=''.join(blocks).replace('<section id','</section><section id',i)
s=s.replace('</section>','',1)+'</section>'
maths=subprocess.check_output(['node','render.cjs',str(base)],input=json.dumps(eq),text=True)
for i,expr in enumerate(json.loads(maths),1):
    tag='EQLATEX%04dEND'%i
    assert tag in s,tag
    s=s.replace(tag,expr)
template="""<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>气体探测器的感应信号与位置读出</title><style>CSSHERE</style></head>
<body id="top"><aside class="sidebar"><div class="toc">目录</div>
<nav>TOCHERE</nav><button id="toggle" type="button">展开全部代码</button></aside>
<main><div class="course-links"><a href="../../reference.html#第四章气体探测器">学习资料与实例</a></div>
CONTENTHERE<footer><a href="../../reference.html#第四章气体探测器">返回气体探测器</a>　·　<a href="#top">回到页首</a></footer></main>
<dialog id="magnify" aria-label="放大插图"><button type="button" id="dismiss">关闭</button><div class="imageview"><img src="data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///ywAAAAAAQABAAACAUwAOw==" alt=""></div></dialog>
<script>
const dialog=document.querySelector('#magnify'), big=dialog.querySelector('img');
for(const img of document.querySelectorAll('figure>img')){
 img.tabIndex=0;
 img.setAttribute('role','button');img.title='点击放大';
 function expand(){
   big.src=img.src;big.alt=img.alt;
   dialog.showModal();
   dialog.querySelector('.imageview').scrollTo(0,0);
 }
 img.addEventListener('click',expand);
 img.addEventListener('keydown',e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();expand();}});
}
dialog.addEventListener('click',e=>{if(e.target===dialog||e.target.id==='dismiss'||e.target===big)dialog.close()});
const btn=document.querySelector("#toggle");btn.addEventListener("click",function(){
let show=btn.innerText.includes("展开");document.querySelectorAll("details").forEach(d=>d.open=show);
btn.innerText=show?"收起全部代码":"展开全部代码";});
const nav=document.querySelectorAll('nav a');const sec=[...document.querySelectorAll('section')];
function update(){let i=sec.findLastIndex(e=>e.getBoundingClientRect().top<170);
nav.forEach((ln,n)=>ln.classList.toggle("active",n===i));}
window.addEventListener('scroll',update,{passive:true});update();
</script></body></html>"""
result=template.replace('CSSHERE',css).replace('TOCHERE',''.join(nav)).replace('CONTENTHERE',s)

soup=Soup(result,'html.parser')
print(len(result),len(eq),'equations',len(soup.select('summary')),'collapsed',len(soup.select('figure img')),'images',len(soup.select('table')),'tables',len(soup.select('section')),'sections')
assert not soup.select('details[open],figure img:not([src^="data:"]),script[src],link[rel=stylesheet],.katex-error')
assert not re.findall(r'url\((?!data:)[^)]+',css)
assert len(soup.select('details'))==len([c for c in book.cells if c.cell_type=='code'])
assert len(soup.select('.katex'))==len(eq)
assert len(nav)==len(soup.select('section'))
for table in soup.select('table'):
    assert len(set(len(row.select('th,td')) for row in table.select('tr')))==1

(here.parent/'Delay_Line_PPAC_time_domain.html').write_text(result,encoding='utf-8')
