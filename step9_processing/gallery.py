"""Сборка локальной галереи из готовых PNG и transforms.json. Нужен только Python."""
import base64, json, sys
from pathlib import Path
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'results'
records=json.loads((out/'transforms.json').read_text(encoding="utf-8"))["models"]
for row in records:
    row["images"]=[]
    for view in ("front","side","top"):
        file=out/"png"/(row["id"]+"_"+view+".png")
        row["images"].append("data:image/png;base64,"+base64.b64encode(file.read_bytes()).decode())
template="""<!doctype html>
<html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>6VXX · Сравнение реконструкций</title>
<style>
*{box-sizing:border-box}body{max-width:1220px;margin:auto;padding:20px 3%;background:#f5f6f7;color:#172939;font:16px/1.45 'Segoe UI',sans-serif}
h1{font-size:clamp(23px,3vw,32px);font-weight:600;letter-spacing:-.7px;margin:0}p{margin:8px 0}
nav,.pick,header{display:flex;align-items:center;gap:12px;flex-wrap:wrap}header{justify-content:space-between}
nav{margin:16px 0}.pick{margin-bottom:5px;justify-content:space-between}select,button{font:inherit;font-weight:600;color:#19354d;padding:6px 10px;border:1px solid #bdc9d1;border-radius:4px;background:white;max-width:100%}
button{cursor:pointer}select:focus,button:hover{border-color:#16817a;color:#116c64}
label{cursor:pointer}input{accent-color:#147469}
article{border:1px solid #d8dee2;border-radius:6px;background:white;margin:10px 0;padding:14px 18px 9px;break-inside:avoid}
.metrics{font-size:15px;font-variant-numeric:tabular-nums}strong{font-weight:600}
.small{color:#485d6d;font-size:14px}figure{margin:0;text-align:center}img{width:100%;display:block}
.trio{display:grid;grid-template-columns:repeat(3,1fr)}figcaption{font-size:14px;font-weight:600}
table{width:100%;border-collapse:collapse;font-size:14px;font-variant-numeric:tabular-nums;background:white}
td,th{padding:7px 8px;text-align:right;white-space:nowrap}td:first-child,th:first-child{text-align:left}
tbody tr{border-top:1px solid #e6eaed;cursor:pointer}tbody tr:hover,.sel{background:#e5f1f0}
details{margin:16px 0}summary{cursor:pointer;font-weight:600}.scroll{overflow:auto}
a{color:#175882}#legend span{font-weight:600;margin-right:10px}
@media(max-width:640px){.trio{grid-template-columns:1fr}body{padding:10px}article{padding:10px}}
@media print{body{background:white;padding:0}nav,button,details{display:none}.trio{grid-template-columns:repeat(3,1fr)}}
</style>
<header><h1>6VXX · Сравнение реконструкций</h1><button onclick="window.print()">Печать</button></header>
<p id="legend"><span style="color:#10498a">● Цепь A</span><span style="color:#00836f">● B</span><span style="color:#8135a0">● C</span><span style="color:#a9590a">● Реконструкция</span></p>
<nav><button id="prev">← Предыдущая</button><button id="next">Следующая →</button>
<label><input type="checkbox" checked id="compare"> Вторая модель</label>
<label><input type="checkbox" id="all"> Все модели</label></nav>
<p class="small">Три ортогональные проекции. Сторона каждого кадра 222 Å. Нажми на проекцию, чтобы открыть полный размер.</p>
<main id="cards"></main>
<details open><summary>Параметры совмещения</summary>
<p class="small">Выбери строку для первого ряда. Знаком * отмечены отражённые модели. Все расстояния даны в Å.</p>
<div class="scroll"><table><thead><tr><th>Модель</th><th>CC</th><th>CC прям.</th><th>CC зерк.</th><th>Угол, °</th><th>tₓ</th><th>tᵧ</th><th>t𝓏</th><th>Δ центра</th><th>RMS ближ.</th></tr></thead><tbody id="metrics"></tbody></table></div></details>
<p class="small">CC — нормированное перекрытие сглаженных форм при σ = 8 Å. RMS ближ. — двустороннее среднеквадратичное расстояние до ближайших точек. Для карт эта метрика не рассчитывалась. Близкие оценки двух ориентаций означают, что выбор зеркального варианта слабо обоснован.</p>
<dialog id="zoom" style="border:1px solid #ccc;padding:4px;max-width:min(93vw,93vh)" onclick="this.close()"><img alt="Полный размер" id="big"></dialog>
<script type="application/json" id="data">DATA_JSON</script>
<script>
const $=i=>document.getElementById(i), D=JSON.parse($('data').textContent);
let selection=[0,Math.max(0,D.findIndex(r=>r.id==='m7_DENSS_P1'))];
const num=(n,k=2)=>n==null?'—':n.toFixed(k).replace('.',',');
const lab=(r,i)=>String(i+1).padStart(2,'0')+' · '+(r.form==='monomer'?'Мономер':'Тример')+' q'+r.id[1]+' · '+r.method+' '+(r.sym==='noC3'?'без C3':r.sym)+(r.id.includes('run')?' ('+r.id.split('run')[1]+')':'')+(r.id.endsWith('j58')?' (шаг 58)':'');
function draw(){
 const showAll=$('all').checked;
 const indices=showAll?D.map((_,i)=>i):selection.slice(0,$('compare').checked?2:1);
 $('cards').innerHTML=indices.map((i,j)=>{
 let r=D[i],name=showAll?'<strong>'+lab(r,i)+'</strong>':'<select aria-label="Модель '+(j+1)+'" onchange="selection['+j+']=Number(this.value);draw()">'+D.map((v,k)=>'<option value="'+k+'" '+(i===k?'selected':'')+'>'+lab(v,k)+'</option>').join('')+'</select>';
 return '<article><div class="pick">'+name+'<div class="metrics"><strong>CC '+num(r.CC,3)+'</strong> · '+(r.hand==='mirror'?'с отражением':'без отражения')+' · Δ центра '+num(r.center_gap_A)+' Å</div></div><div class="small">'+r.id+(r.notes?' · '+r.notes:'')+'</div><div class="trio">'+['Спереди · −Y','Сбоку · +X','Сверху · +Z'].map((v,n)=>'<figure><img alt="'+v+'" src="'+r.images[n]+'" onclick="document.getElementById(&quot;big&quot;).src=this.src;document.getElementById(&quot;zoom&quot;).showModal()"><figcaption>'+v+'</figcaption></figure>').join('')+'</div></article>'}).join('');
 $('metrics').innerHTML=D.map((r,i)=>'<tr class="'+(selection[0]===i?'sel':'')+'" onclick="choose('+i+')"><td>'+r.id+(r.hand==='mirror'?' *':'')+'</td>'+[r.CC,r.CC_direct,r.CC_mirror,r.angle_deg,r.tx_A,r.ty_A,r.tz_A,r.center_gap_A,r.NN_RMS_A].map((x,k)=>'<td>'+num(x,k<3?4:2)+'</td>').join('')+'</tr>').join('');
}
function choose(i){selection[0]=(i+D.length)%D.length;$('all').checked=false;draw();window.scrollTo(0,0)}
$('next').onclick=()=>choose(selection[0]+1);$('prev').onclick=()=>choose(selection[0]-1);
$('compare').onchange=$('all').onchange=draw;draw();
</script></html>"""
(out/'compare.html').write_text(template.replace('DATA_JSON',json.dumps(records,ensure_ascii=False).replace('</','<\\/')),encoding='utf-8')
