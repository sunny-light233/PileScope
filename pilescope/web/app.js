"use strict";
const el = id => document.getElementById(id);
const {rows, metrics:m, info, vcf} = JSON.parse(el("payload").textContent);
const gt = ["0/0","0/1","1/1"], terms = ["纯合参考","杂合","纯合变异"];
const result = {TP:"检出且分型正确",TN:"参考型正确",FP:"误报",FN:"漏报",GT:"分型错误"};
const escapeText = s => String(s).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;");
const pct = n => n == null ? "—" : (n*100).toFixed(2)+"%";
const badge = (name, text=name) => '<span class="tag '+name+'">'+text+'</span>';
const isCascade=m.network==="cascade";
const modelName = isCascade?"两级模型":info.mode==="fusion" ? "融合模型" : "统计模型";
el("source").hidden=!isCascade;
const reasons={accepted:"高置信直接判定",long_indel:"插入或缺失超过 5 bp",repeat:"重复序列",
  competing:"邻近或竞争变异",weak_flanks:"覆盖或侧翼证据不足",discordant:"分型与支持率不符",
  low_gq:"小模型 GQ 不足",uncalibrated:"校准证据不足"};
el("reason").hidden=!isCascade;
for(const k of Object.keys(m.reasons||{})) el("reason").add(new Option(reasons[k],k));
if(m.has_bed){
  result.Excluded="置信区间外";
  el("status").add(new Option("置信区间内","Scored"));
  el("status").value="Scored";
}
let selected = rows.findIndex(r=>m.has_bed?(r.confident && r.length>5):m.simulation==="complex"?r.length>=21:
    r.gt===1 && r.status==="PASS" && r.kind==="SNP" && r.dp>=20 && r.dp<=25);
let channel = "碱基";
const dataset=({stress:"模拟压力测试",standard:"常规模拟数据",complex:"复杂区域模拟",complex_stress:"复杂区域压力测试"})[m.simulation]||m.sample||"";
if(dataset) document.title="PileScope · "+dataset;
const shapes = {
  db:'<ellipse cx="12" cy="5" rx="8" ry="3"/><path d="M4 5v14a8 3 0 0 0 16 0V5M4 12a8 3 0 0 0 16 0"/>',
  model:'<path d="m12 3 10 5-10 5L2 8zM2 12l10 5 10-5M2 16l10 5 10-5"/>',
  target:'<circle cx="12" cy="12" r="8"/><circle cx="12" cy="12" r="3"/><path d="M12 2v3m0 14v3M2 12h3m14 0h3"/>',
  pass:'<circle cx="12" cy="12" r="9"/><path d="m8 12 3 3 6-6"/>',
  filter:'<path d="M3 5h18l-7 8v5l-4 2v-7z"/>',
  reads:'<path d="M2 4h11m3 0h5M5 9h11m3 0h3M2 14h6m3 0h8M5 19h7m3 0h7"/>',
  predict:'<path d="M10 3a9 9 0 1 0 11 11H10zM14 2v8h8a9 9 0 0 0-8-8Z"/>',
  bars:'<path d="M4 20v-6h3v6zm7 0V4h3v16zm7 0V9h3v11z"/>',
  pulse:'<path d="M2 13h5l3-9 4 16 3-10 2 3h3"/>',
  grid:'<path d="M3 3h18v18H3zM3 9h18m-18 6h18M9 3v18m6-18v18"/>',
  branch:'<path d="M6 4v16M18 7v2q0 6-12 6"/><circle cx="18" cy="5" r="2"/><circle cx="6" cy="20" r="2"/>',
  expand:'<path d="M3 9V3h6m6 0h6v6M3 15v6h6m6 0h6v-6"/>',
  close:'<path d="m5 5 14 14M5 19 19 5"/>'
};
const icon = key => '<svg viewBox="0 0 24 24" aria-hidden="true">'+shapes[key]+'</svg>';

// A decorative helix, drawn once and reused in the overview of each tab.
function helixArt(){
  const svg=el("art").content.firstElementChild;
  const f=v=>v.toFixed(1);
  const point=(x,phase,offset=0)=>{
    const t=x/35+phase+offset*.028, d=Math.sin(t)*(50+offset);
    return f(x+.23*d+11*Math.cos(t))+","+f(142-x*.255+d);
  };
  let paths="";
  for(let i=0;i<90;i++){
    paths+='<circle cx="'+(i*181%379)+'" cy="'+(i*i*53%181)+'" r="'+(.6+i%5*.16)+'" fill="#cddeff" opacity="'+(.15+i%4*.1)+'"/>';
  }
  for(let x=0;x<415;x+=7){
    paths+='<path d="M'+point(x,0)+'L'+point(x,Math.PI)+'" stroke="#b7baff" stroke-width="1.4" opacity=".42"/>';
  }
  for(const [phase,color] of [[0,"#85deec"],[Math.PI,"#c9acff"]]){
    for(let k=-6;k<=6;k++){
      let d="M";
      for(let x=0;x<=415;x+=3) d+=point(x,phase,k)+" ";
      paths+='<path d="'+d+'" fill="none" stroke="'+color+'" opacity="'+(k===0 ? .95 : .38)+'" stroke-width="'+(k===0?2:.7)+'"/>';
    }
    for(let x=0;x<415;x+=7){
      const [cx,cy]=point(x,phase).split(",");
      paths+='<circle cx="'+cx+'" cy="'+cy+'" r="'+f(2+.8*Math.cos(x/35+phase))+'" fill="'+color+'"/>';
    }
  }
  svg.innerHTML=paths;
  return svg.outerHTML;
}
const helix=helixArt();
el("dataset").innerHTML=dataset?icon("db")+escapeText(dataset):"";
el("run").innerHTML=[
  ["model",modelName],["target","全区候选 <b>"+rows.length+"</b>"],
  ["pass","通过 <b>"+(m.filters.PASS||0)+"</b>"],["filter","QUAL ≥ "+m.threshold]
].map(([key,text])=>'<span>'+icon(key)+text+'</span>').join("");

if(m.model) for(const [v,label] of Object.entries(result)) el("status").add(new Option(label,v));
function filter() {
  const q=el("search").value.toLowerCase().trim(), kind=el("kind").value, status=el("status").value;
  const ids=rows.map((_,i)=>i).filter(i=>{
    const r=rows[i];
    return (r.chrom+":"+r.pos).toLowerCase().includes(q) && (!kind || kind===r.kind)
        && (!status || r.status===status || r.result===status || (status==="Scored" && r.confident))
        && (!el("source").value || r.source===el("source").value)
        && (!el("reason").value || r.route_reason===el("reason").value);
  });
  if(!ids.includes(selected)) selected=ids[0];
  el("count").innerHTML="<b>"+ids.length+"</b> / "+rows.length;
  for(const id of ["kind","status","reason","source"]){
    const select=el(id);
    select.title=select.selectedOptions[0]?.text || "";
    select.classList.toggle("active",!!select.value);
  }
  el("list").innerHTML=ids.map(i=>{
    const r=rows[i];
    const change=r.length>5?(r.kind==="INS"?"+":"−")+r.length+" bp":r.ref+" → "+r.alt;
    return '<button class="item" data-id="'+i+'"><span>'+r.pos+'</span><span>'+change+
      '</span>'+badge(r.status)+'</button>';
  }).join("") || '<div class="empty">没有符合条件的候选</div>';
  choose(selected,true);
}
function choose(i,scroll) {
  selected=i;
  const old=el("list").querySelector(".chosen");
  if(old){old.classList.remove("chosen");old.removeAttribute("aria-current");}
  const item=el("list").querySelector('[data-id="'+i+'"]');
  if(!item){el("detail").innerHTML='<div class="empty">暂无位点可显示</div>';return;}
  item.classList.add("chosen");
  item.setAttribute("aria-current","true");
  const r=rows[i];
  const facts=[["覆盖深度",r.dp+"×"],["变异比例",pct(r.ad[1]/r.dp)],["QUAL",r.qual.toFixed(2)],["GQ",r.gq]];
  if(r.length) facts.push(["长度",r.length+" bp"]);
  if(r.truth!==undefined) facts.push(["真值",gt[r.truth]]);
  if(isCascade) facts.push(["小模型 GQ / 门槛",r.small_gq+" / "+(r.kind==="SNP"?m.snp_gq:m.indel_gq)]);
  if(r.resolution==="joint") facts.push(["联合推断前",gt[r.raw_gt]]);
  const stats=[["参考读段",r.ad[0]],["变异读段",r.ad[1]],["其他读段",r.dp-r.ad[0]-r.ad[1]],
    ["平均 BQ",(r.ref_bq??"—")+" / "+r.bq],
    ["平均 MQ",(r.ref_mq??"—")+" / "+r.mq],["变异链偏倚",r.skew]];
  el("detail").innerHTML='<div class="summary">'+helix+'<div class="position"><strong>'+escapeText(r.chrom)+':'+r.pos+
    '</strong><b>'+r.ref+' → '+r.alt+'</b>'+badge("type",r.kind)+'<div class="tags">'+badge(r.status)+
    (isCascade?badge("via",r.source==="stats"?"小模型直接判定":"卷积模型复核"):"")+
    (r.resolution?badge("via",r.resolution==="joint"?"联合推断":"重叠筛选"):"")+
    (r.result?badge(r.result,result[r.result]):"")+'</div></div><div class="facts">'+
    facts.map(([k,v])=>'<span>'+k+'<b>'+v+'</b></span>').join("")+'</div></div>'+
    '<div class="body"><div class="pile"><div class="between"><h2>'+icon("reads")+'读段堆叠图</h2><div class="tools"><div class="switch">'+
    ["碱基","质量","链向","同聚物"].map(k=>'<button data-channel="'+k+'">'+k+'</button>').join("")+
    '</div><button id="expand" aria-label="放大堆叠图" title="放大堆叠图">'+icon("expand")+'</button></div></div><div class="legend" id="legend"></div><div class="gridbox"><div class="grid" id="grid"></div></div>'+
    '<p class="hint">紫框标出候选位置，左侧箭头表示链向，右侧为比对质量。显示 '+r.reads.length+
    ' / '+r.dp+' 条读段，悬停查看单格数值。</p>'+
    '<div class="context">'+(isCascade?'<b>'+reasons[r.route_reason]+'</b>　小模型 '+gt[r.small_gt]+
    (r.source==="fusion"?' → 复核 '+gt[r.raw_gt??r.gt]:''):'局部序列证据')+
    '<div><span>双侧覆盖 '+pct(r.bridge)+'</span><span>邻近变化 '+pct(r.nearby)+'</span><span>重复跨度 '+r.repeat+
    ' bp</span><span>其他等位 '+pct(r.other)+'</span></div>'+
    (r.length>5?'<div>图中仅展示锚点附近 21 列，双侧覆盖按整个变异两端各 5 个参考位置计算。</div>':'')+'</div></div>'+
    '<div class="scores"><div class="prediction"><h2>'+icon("predict")+'基因型预测</h2>'+
    '<div class="big"><div class="ring" style="--score:'+pct(r.prob[r.gt])+'"><b>'+gt[r.gt]+'</b></div>'+
    '<div><strong>'+terms[r.gt]+'</strong><small>预测概率 '+pct(r.prob[r.gt])+'</small></div></div>'+
    r.prob.map((p,j)=>'<div class="prow '+(j===r.gt?"winning":"")+'"><div class="between"><span>'+gt[j]+'　'+terms[j]+'</span><b>'+pct(p)+
      '</b></div><div class="track"><i class="'+(j===r.gt?"win":"")+'" style="width:'+p*100+'%"></i></div></div>').join("")+
    '</div><div class="evidence"><h2>'+icon("bars")+'读段证据</h2>'+stats.map(([k,v])=>'<div class="between stats">'+k+'<b>'+v+'</b></div>').join("")+
    '<p>BQ 和 MQ 按参考 / 变异的顺序显示。链偏倚越接近 1，支持变异的读段越集中在单一方向。'+
    (isCascade?'小模型 GQ 的右侧数字为本类型的接受门槛。':'')+'</p></div></div></div>';
  pile();
  if(scroll) el("list").scrollTop=item.offsetTop-el("list").firstChild.offsetTop-2*item.offsetHeight;
}
function pile(){
  const r=rows[selected];
  document.querySelectorAll("[data-channel]").forEach(btn=>btn.setAttribute("aria-pressed",btn.dataset.channel===channel));
  el("legend").innerHTML=channel==="同聚物"?"蓝色标出原始读段中连续至少 3 个相同的碱基。悬停查看读段一致性。":
    channel==="质量"?"颜色越亮，碱基质量越高（0–40）":channel==="链向"?
    '<i class="A">→</i> 正链 <i class="indel">←</i> 负链':
    [..."ACGT"].map(x=>'<i class="'+x+'">'+x+'</i>').join("")+
    '<i class="indel">+</i> 插入 <i class="indel">−</i> 缺失 <span>· 匹配参考</span>';
  const seq=(left,mid,right,cls="")=>'<div class="seq '+cls+'"><span>'+left+'</span>'+mid+'<span>'+right+'</span></div>';
  const cells=(s,fn)=>[...s].map((x,j)=>{
    const [text,c="",style="",hint=""]=fn(x,j);
    return '<span class="'+c+(j===10?" focus":"")+'" style="'+style+'" title="'+hint+'">'+text+'</span>';
  }).join("");
  el("grid").innerHTML='<div class="sticky">'+seq("偏移",cells(r.window,(_,j)=>[j%5?"":j-10]),"MQ","ruler")+
    seq("参考",cells(r.window,x=>[x,x]),"")+'</div>'+r.reads.map(([s,q,mq,rev,alt,hp,identity])=>
      seq(rev?"←":"→",cells(s,(x,j)=>{
        if(x===" ") return [""];
        const bq=q.charCodeAt(j)-48;
        const hint="位置 "+(r.pos+j-10)+" · BQ "+bq+" · MQ "+mq+" · 一致性 "+identity+"%"+(alt?" · 支持变异":"");
        const match=x===r.window[j];
        let cls=match?"match":x==="+"||x==="-"?"indel":x, style="";
        if(channel==="质量"){cls="";style="background:rgba(112,213,213,"+Math.min(1,.08+bq/47)+");color:"+(bq>19?"#0a202e":"#ecffff");}
        if(channel==="链向") cls=rev?"indel":"A";
        if(channel==="同聚物") return [x,hp[j]==="1"?"runbase":"match","",hint];
        return [match?"·":x,cls,style,hint];
      }),mq,alt?"support":"")).join("");
}
function table(head,values,cls=""){
  const tr=(row,k)=>row.map(v=>"<"+k+">"+v+"</"+k+">").join("");
  return '<div class="tablebox"><table class="'+cls+'"><thead><tr>'+tr(head,"th")+'</tr></thead><tbody>'+
    values.map(row=>'<tr class="'+(row[0]===modelName?"mainRow":"")+'">'+tr(row,"td")+'</tr>').join("")+'</tbody></table></div>';
}
function comparison(pairs){
  return table(["方法或类别","检出 TP","误报 FP","漏报 FN","精确率","召回率","F1","分型一致率","严格 F1"],
    pairs.map(([k,v])=>[k,v.tp,v.fp,v.fn,...[v.precision,v.recall,v.f1,v.concordance,v.genotype_f1].map(pct)]));
}
function curve(){
  const h=info.history, top=Math.max(...h.flatMap(t=>[t.loss,t.val_loss]),.01)*1.1;
  const x=i=>45+i*420/Math.max(1,h.length-1), y=v=>178-v/top*155;
  const line=(k,c)=>'<polyline fill="none" stroke="'+c+'" stroke-linejoin="round" stroke-width="2.5" points="'+
    h.map((v,i)=>x(i)+","+y(v[k])).join(" ")+'"/>'+h.map((v,i)=>'<circle fill="'+c+'" cx="'+x(i)+'" cy="'+y(v[k])+
    '" r="3"><title>第 '+v.epoch+' 轮 · '+v[k].toFixed(4)+'</title></circle>').join("");
  return '<svg class="curve" viewBox="0 0 490 213" font-size="12" fill="#a5b7d1">'+
    [0,.25,.5,.75,1].map(a=>'<text x="3" y="'+(y(a*top)+4)+'">'+(a*top).toFixed(2)+'</text><path stroke="#ffffff19" d="M45 '+
    y(a*top)+'h420"/>').join("")+line("loss","#75dcca")+line("val_loss","#bcacff")+
    h.map((v,i)=>i%Math.ceil(h.length/10)?"":'<text text-anchor="middle" x="'+x(i)+'" y="201">'+v.epoch+'</text>').join("")+'</svg>';
}
function evaluate(){
  const panel=(title,body,wide=false,key="bars")=>'<div class="panel '+(wide?"wide":"")+'"><h2>'+icon(key)+title+'</h2>'+body+'</div>';
  let html="";
  if(m.model){
    const scores=[["精确率",m.model.precision],["召回率",m.model.recall],["检出 F1",m.model.f1],
      ["分型一致率",m.model.concordance],["严格 F1",m.model.genotype_f1]];
    html+='<div class="summary overview wide">'+helix+'<div class="facts">'+scores.map(([name,v])=>
      '<span>'+name+'<b>'+pct(v)+'</b></span>').join("")+'</div></div>';
  }
  if(m.has_bed && m.model){
    const errors=[];
    rows.forEach((r,i)=>{
      if(!["FN","FP","GT"].includes(r.result)) return;
      const locus=escapeText(r.chrom)+":"+r.pos;
      errors.push(['<button class="locus" data-row="'+i+'">'+locus+'</button>',
        r.ref+' → '+r.alt,gt[r.truth],r.status==="PASS"?gt[r.gt]:"未通过",badge(r.result,result[r.result])]);
    });
    for(const [c,p,a,b,t] of m.missed)
      errors.push([escapeText(c)+":"+p,a+" → "+b,gt[t],"未进入候选",badge("FN","漏报")]);
    const typed=m.model.matrix[1][1]+m.model.matrix[2][2];
    html+=panel("置信区间内的验证结果",'<p>本次在 '+m.confident_bases.toLocaleString("zh-CN")+
      ' bp 内评估 '+(rows.length-m.excluded)+' 条候选。'+m.truth_count+' 条真值中检出 '+m.model.tp+
      ' 条，分型正确 '+typed+' 条。区间外的结果保留在 VCF 中，不参与计分。</p>'+
      (errors.length?table(["位置","等位变化","真值","最终结果","类型"],errors,"errors"):""),true,"pass");
  }
  if(isCascade){
    const fast=m.routing.stats||0, slow=m.routing.fusion||0;
    html+=panel("两级推理",'<div class="between routing"><button data-via="stats">小模型直接判定 '+fast+
      ' 条</button><button data-via="fusion">卷积模型复核 '+slow+' 条</button></div>'+
      '<div class="route" '+(rows.length?"":"hidden")+'><i style="width:'+100*fast/Math.max(1,rows.length)+'%"></i><b></b></div>'+
      '<p>SNP 的 GQ 门槛为 '+m.snp_gq+'，插入和缺失为 '+m.indel_gq+'。'+
      (rows.length?pct(fast/rows.length)+' 的候选跳过卷积推理。':'')+'高风险候选即使达到 GQ 门槛也会复核。</p>'+
      '<div class="reasons">'+Object.entries(m.reasons).map(([k,n])=>'<button data-reason="'+k+'">'+reasons[k]+'<b>'+n+'</b></button>').join("")+'</div>'+
      (m.review?'<p>计分范围内复核 '+m.review.scored+' 条。按过滤前分型统计，纠正 '+m.review.corrected+' 条，原先正确但复核后出错 '+m.review.worsened+' 条。</p>':'')+
      (m.small_calibration.count?'<p>独立校准集 '+m.small_calibration.count+' 条。小模型温度 '+m.small_calibration.temperature+
        '，融合模型温度 '+(m.calibration.temperature??1)+'。最终 QUAL 门槛 '+m.threshold+'（'+
        ({validation:"独立验证集选择",manual:"手动指定",default:"默认值"})[m.threshold_source]+'）。</p>':'')+
      (m.disabled.length?'<p>校准样本不足或误差超限，该类别全部复核（'+m.disabled.join(", ")+'）。</p>':''),true,"branch");
  }
  if(m.model){
    const methods=[[modelName,m.model]];
    if(m.ablation) methods.push(["仅统计特征",m.ablation]);
    methods.push(["频率规则",m.baseline]);
    html+=panel("变异检出与基因分型",'<p>真值 '+m.truth_count+' 条，其中 '+m.missed.length+
      ' 条未进入候选。'+(m.has_bed?'评估已排除置信区间外的 '+m.excluded+' 条候选。':'')+
      '分型一致率只统计检出的真变异，严格 F1 还要求基因型相同。</p>'+comparison(methods)+
      (m.missed.length?'<details><summary>未进入候选的真变异</summary>'+table(["序列","位置","参考","变异","真值"],
      m.missed.map(([c,p,a,b,t])=>[escapeText(c),p,a,b,gt[t]]))+'</details>':""),true);
  }
  html+=panel(info.mode==="fusion"?"融合模型训练损失":"统计模型训练损失",'<p><b style="color:#75dcca">● 训练集 '+info.train_size+'</b>　<b style="color:#bcacff">● 验证集 '+
      info.validation_size+'</b>　最佳轮次 '+info.best_epoch+' / '+info.history.length+'　参数量 '+info.parameters+'</p>'+curve(),false,"pulse");
  if(m.model){
    html+=panel("基因型混淆矩阵",'<p>行是真值，列是通过过滤后的预测。未通过及未检出均计入 0/0。</p>'+
      table(["真值 / 预测",...gt],m.model.matrix.map((row,i)=>[gt[i],...row]),"matrix")+
      '<p>范围为候选与真值的并集，不含全序列的其他参考位置。</p>',false,"grid");
    html+=panel("按变异类型统计",comparison(Object.entries(m.by_type)),true);
    if(Object.keys(m.by_length).length) html+=panel("按插入与缺失长度统计",comparison(Object.entries(m.by_length)),true);
    html+=panel("改变 QUAL 阈值对检出的影响",'<p>基于同一组预测重新过滤。导出的 VCF 仍使用阈值 '+m.threshold+'。</p>'+
      comparison(Object.entries(m.sweep).map(([q,v])=>["QUAL ≥ "+q,v])),true);
  }else html+=panel("本次推理","<p>未提供真值，无法计算检出率和分型一致率。</p>"+table(["状态","数量"],Object.entries(m.filters)));
  el("evaluation").innerHTML=html;
}
for(const id of ["search","kind","status","source","reason"]) el(id).oninput=filter;
el("evaluation").onclick=event=>{
  const button=event.target.closest("button");
  if(!button) return;
  if(button.dataset.row!==undefined){
    selected=Number(button.dataset.row);
    for(const id of ["search","kind","source","reason"]) el(id).value="";
    el("status").value="Scored";
    el("browse").click();filter();window.scrollTo(0,0);
    return;
  }
  if(!button.dataset.via && !button.dataset.reason) return;
  for(const id of ["search","kind","status"]) el(id).value="";
  el("reason").value=button.dataset.reason||"";
  el("source").value=button.dataset.via||"";
  el("browse").click();filter();window.scrollTo(0,0);
};
el("list").onclick=e=>{const btn=e.target.closest(".item");if(btn) choose(+btn.dataset.id,false);};
function togglePile(){
  const pileBox=document.querySelector(".pile");
  const enlarged=pileBox.classList.toggle("enlarged");
  document.body.classList.toggle("zoom",enlarged);
  for(const selector of ["header",".intro","aside",".summary",".scores","footer"]) document.querySelector(selector).inert=enlarged;
  const text=enlarged?"还原堆叠图":"放大堆叠图";
  el("expand").title=text;
  el("expand").setAttribute("aria-label",text);
  el("expand").innerHTML=icon(enlarged?"close":"expand");
  el("expand").focus({preventScroll:true});
  if(enlarged){
    const box=document.querySelector(".gridbox");
    box.scrollLeft=(box.scrollWidth-box.clientWidth)/2;
  }
}
document.addEventListener("keydown",e=>{
  if(e.key==="Escape" && document.body.classList.contains("zoom")) togglePile();
});
el("detail").onclick=e=>{
  if(e.target.closest("#expand")) togglePile();
  if(e.target.dataset.channel){
    const box=document.querySelector(".gridbox"), top=box.scrollTop;
    channel=e.target.dataset.channel;
    pile();
    box.scrollTop=top;
  }
};
for(const id of ["browse","assess"]) el(id).onclick=()=>{
  const view=id==="browse";
  el("viewer").hidden=!view;el("evaluation").hidden=view;
  el("browse").setAttribute("aria-pressed",view);el("assess").setAttribute("aria-pressed",!view);
  el("title").textContent=view?"变异证据浏览器":"模型评估";
};
el("save").onclick=()=>{
  const a=document.createElement("a");
  a.href=URL.createObjectURL(new Blob([vcf],{type:"text/plain"}));a.download="calls.vcf";a.click();
  setTimeout(()=>URL.revokeObjectURL(a.href),1000);
};
filter();evaluate();
