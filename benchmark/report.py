"""Produce an offline HTML comparison from measured arrays and figures."""
from __future__ import annotations
from pathlib import Path
import base64
import argparse
import json
from html import escape as esc
import math

ROOT=Path(__file__).resolve().parents[1]
CREDIT='Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. Vesuvius Challenge – CT Scans of Herculaneum Papyri. Vesuvius Challenge.'
LABELS={'harmonic':'Harmonic','bilaplace':'Squared Laplacian','bending':'Thin-plate bending',
        'thin_plate_spline_2':'TPS · 2 rings','thin_plate_spline_4':'TPS · 4 rings','cubic_4':'Cubic RBF · 4',
        'quintic_4':'Quintic RBF · 4','matern_iso':'Matérn · isotropic','gap':'Recto · directional'}
KIND={'median':('Lower median','中间样例'),'max':('Largest mean error','平均误差最大'),
      'peak':('Worst kept vertex','保留样例中单点误差最大'),'natural':('Untraced region','原有缺口')}
COLORS={'input':'#ffda67','harmonic':'#9deaf9','cubic':'#ffbf55','gap':'#48f0bd','reference':'#faf3ff'}


def txt(a,b):
    return '<span class="en">'+esc(str(a))+'</span><span class="zh" lang="zh-CN">'+esc(str(b))+'</span>'


def read(p):
    return json.loads(p.read_text())


def table(header,rows):
    return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+x+'</th>' for x in header)+\
           '</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(x)+'</td>' for x in r)+'</tr>' for r in rows)+'</tbody></table></div>'


def picture(p):
    return 'data:image/png;base64,'+base64.b64encode(p.read_bytes()).decode()


def curves(group,layer):
    lines=group['lines'][layer]
    segments=' '.join(f'M{a[0]} {a[1]} L{b[0]} {b[1]}' for a,b in lines)
    return ('<svg aria-hidden="true" viewBox="0 0 161 161">'
            f'<path fill="none" stroke="#0c171a" stroke-width="1.9" d="{segments}"/>'
            f'<path fill="none" stroke="{COLORS[layer]}" stroke-width="1.04" d="{segments}"/></svg>')


def view(case,loc,profiles):
    original=case['kind']=='natural'
    info=case['info']
    status=txt('Hold empty','保留空白') if case['flags'] else txt('For CT review','供人工复核')
    shade='warn' if case['flags'] else 'review'
    title=txt(*KIND[case['kind']])+' · '+esc(case['scroll'])
    if original:
        title+=' / '+str(info['id'])
        match=next(m for m in profiles if m['scroll']==case['scroll'] and m['component']==info['id'])
        a=match['proposed']
        b=match['boundary']
        stats=(f"{a['count']} "+txt('proposals','候选点')+' · '+txt('Median profile correlation','灰度剖面相关系数中位数')
              +f" {a['center_correlation']:.3f} / {b['center_correlation']:.3f} "+txt('(proposed / boundary)','（候选／边界）')
              +' · '+txt('Median absolute shift','匹配位移绝对值中位数')+f" {a['median_abs_shift']:.1f} vx")
    else:
        stats=(txt('Trial','轮次')+f" {info['trial']} · {info['area']} "+txt('hidden vertices','遮挡点')+' · '+
               txt('Mean / peak 3D error','三维平均／最大误差')+
               f" {info['methods']['gap']['mean']:.3f} / {info['methods']['gap']['peak']:.3f} vx")
    xy=picture(loc/(case['stem']+'-xy.png'))
    parts=[]
    label={'input':txt('Before','修补前'),'harmonic':'Harmonic','cubic':'Cubic RBF',
           'gap':'Recto','reference':txt('Reference','留出参考')}
    for key,paths in case['lines'].items():
        value='—'
        if not original and key not in ('input','reference'):
            identifier='cubic_4' if key=='cubic' else key
            value=f"{info['methods'][identifier]['mean']:.3f} vx"
        file=picture(loc/(case['stem']+'-'+key+'.png'))
        parts.append(f'<figure><figcaption>{label[key]}</figcaption><img width="161" height="161" alt="{key}" src="{file}">'
                     f'<div class="xy"><img width="161" height="161" alt="XY" src="{xy}">{curves(case,key)}</div>'
                     f'<small>{value}</small></figure>')
    grid='natural' if original else 'hold'
    msg=''
    if not original and case['flags']:
        msg=txt('Recto is displayed for comparison only. It would be withheld.','图中 Recto 仅供比较。这一处实际不会导出填补结果。')
    if original:
        msg=txt('No ground truth. A continuous contour can still occupy the wrong sheet.','这里没有已知真值。即使线条连续，也可能落到另一层。')
    center=', '.join(map(str,case['center']))
    lo,hi=case['window']
    return (f'<article id="{case["stem"]}"><div class="bar"><h3>{title}</h3><b class="{shade}">{status}</b></div>'
            f'<p>{stats}</p><div class="croplabel">XYZ {center}　·　XY {lo:g}–{hi:g}　·　161 × 161</div>'
            f'<div class="windows"><div class="plots {grid}">'+''.join(parts)+'</div></div>'
            +('<p class="msg">'+msg+'</p>' if msg else '')+'</article>')


def scatter(rows):
    to_x=lambda v:72+824*(math.log1p(v)/math.log(11))
    to_y=lambda v:283-249*(min(max(v,0),7)/7)
    dots=['<svg class="scatter" role="img" aria-label="Uncertainty versus mean error" viewBox="0 0 936 350">']
    for i in range(8):
        y=to_y(i)
        dots.append(f'<path d="M72 {y} H896" stroke="#dfe4da"/><text x="52" y="{y+5}" text-anchor="end">{i}</text>')
    for i in (0,1,2,4,6,10,15,20):
        x=to_x(i*.5)
        dots.append(f'<path d="M{x} 34 V283" stroke="#dfe4da"/><text x="{x}" y="305" text-anchor="middle">{i*.5:g}</text>')
    dots.append('<text x="72" y="21">Mean error (vx)</text><text x="487" y="339" text-anchor="middle">Mean predicted RMS (vx) · log(1 + RMS) axis</text>')
    for item in rows:
        x=to_x(item['diagnostics']['rms'])
        y=to_y(item['methods']['gap']['mean'])
        fill='#b2532c' if item['flags'] else '#007766'
        tooltip=f"{item['scroll']} / {item['trial']} · {item['area']} · {item['methods']['gap']['mean']:.3f} vx"
        dots.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.3" fill="{fill}" fill-opacity=".67"><title>{esc(tooltip)}</title></circle>')
    return ''.join(dots)+'</svg>'


def main(records,panels,out):
    s=read(records/'summary.json')['summary']
    test=s['test']
    trials=read(records/'trials.json')
    profiles=read(records/'profiles.json')
    field=read(records/'real-audit.json')
    examples=read(panels/'index.json')
    test_rows=[q for q in trials if q['scroll'] in ('PHerc0841','PHerc0172','PHerc0211')]
    assert len(test_rows)==192 and len(examples)==13 and len(profiles)==6
    assert test['all']['points']==10368 and test['review']['holes']==106
    assert sum(r['sites']['review_proposal'] for r in field.values())==65
    approved=[r for r in test_rows if not r['flags']]
    assert sum(r['methods']['gap']['mean']>2 for r in test_rows)==22
    assert all(r['methods']['gap']['mean']<=2 for r in approved)
    assert sum(r['methods']['gap']['peak']>5 for r in approved)==1
    common=[txt('Method','方法'),txt('Mean','均值'),txt('Median','中位数'),txt('Normal','法向误差'),
            txt('Point P95','单点 P95'),txt('Worst','最大单点误差'),txt('CPU ms','CPU 毫秒')]
    def comparison(key):
        values=test[key]['methods']
        rows=[]
        for k,label in LABELS.items():
            stats=values[k]
            rows.append([label]+[f'{stats[t]:.4f}' for t in ('mean','median','normal','p95_point','max_point','median_ms')])
        return table(common,rows)
    by_scroll=[]
    for name in ('PHerc0841','PHerc0172','PHerc0211'):
        a=s[name]
        by_scroll.append([name,a['review']['holes'],a['skipped']['holes']]+[
            f"{a['all']['methods'][t]['mean']:.3f}" for t in ('cubic_4','matern_iso','gap')])
    by_scroll=table([txt('Scroll','古卷'),txt('Keep','复核'),txt('Skip','拒填'),'Cubic','Matérn','Recto'],by_scroll)
    evidence=[]
    for m in profiles:
        a,b=m['proposed'],m['boundary']
        evidence.append([m['scroll']+' / '+str(m['component']),a['count'],b['count'],
                         f"{a['center_correlation']:.3f}",f"{b['center_correlation']:.3f}",
                         f"{a['median_abs_shift']:.1f}",a['above_four']])
    evidence=table([txt('Scroll / ID','卷 / 编号'),txt('Gap n','候选点'),txt('Ring n','邻域点'),
         txt('Gap r','候选相关系数'),txt('Ring r','边界相关系数'),txt('|Shift|','绝对位移'),'> 4 vx'],evidence)
    by_kind=lambda kinds:''.join(view(q,panels,profiles) for kind in kinds for q in examples if q['kind']==kind)
    theme=(ROOT/'benchmark/style.css').read_text()
    brief=txt('A conservative proposal for small gaps in traced papyrus surfaces.','古卷表面小缺口的保守修补方案')
    title=txt('Which gaps should stay open?','哪些缺口应该保留？')
    intro=txt('Three unseen scrolls test the geometry. CT sections show why even the best-looking patch needs human review.',
              '用三卷未参与调参的古卷检验几何误差，再看原始 CT 切面，判断哪些位置仍需人工核查。')
    doc=f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="referrer" content="no-referrer"><meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; img-src data:; base-uri 'none'; form-action 'none'">
<title>Recto · TIFXYZ / 古卷表面缺口实验</title><style>{theme}</style></head><body>
<input class="opt" type="checkbox" id="cn"><input class="opt" type="checkbox" id="plain">
<main><header><div class="bar"><div class="brand">RECTO　/　TIFXYZ　&nbsp; 0.1</div><label for="cn" class="pill">{txt('中文','English')}</label></div>
<h1>{title}</h1><p class="line">{brief}</p><p>{intro}</p>
<section class="stats">
<div><strong>192</strong>{txt('held-out gaps','模拟缺口')}</div>
<div><strong>0.907</strong>{txt('mean error · voxels','平均误差 · 体素')}</div>
<div><strong>106</strong>{txt('for human review','留作人工复核')}</div>
<div><strong>86</strong>{txt('left empty','保留空白')}</div></section>
</header>
<nav><a href="#bench">{txt('Results','对照结果')}</a><a href="#checks">{txt('Withheld areas','模拟缺口')}</a><a href="#actual">{txt('Natural holes','真实缺口')}</a><a href="#terms">{txt('Sources','来源')}</a><label for="plain">{txt('Hide overlays','隐藏轮廓')}{txt('Show overlays','显示轮廓')}</label></nav>
<section id="bench"><p class="over">01　/　{txt('Reserved scrolls','留出测试')}</p>
<h2>{txt('A modest gain over the closest control','与最接近的对照相比，改善幅度有限')}</h2>
<p>{txt('The directional fit averaged 0.9066 voxels across gaps, compared with 0.9434 for the isotropic Matérn control. This is a 3.9% reduction in this experiment. Cubic RBF performed better on PHerc0841, with a slightly lower pooled point P95 and a smaller worst point error across the test set.',
'按缺口等权计算，方向性拟合平均误差 0.9066 个体素，各向同性 Matérn 对照为 0.9434，前者在本实验约低 3.9%。PHerc0841 单卷上三次径向基函数表现更好，它在整个测试集的单点 P95 和最差单点误差也更低。')}</p>
{comparison('all')}
<p class="fine">{txt('All estimates, including withheld proposals, on 10,368 hidden sites. Lower is better. Mean, median and absolute normal error use one observation per gap. P95 and worst pool individual points. CPU is median single-process time per gap, excluding I/O. Recto includes geometry diagnostics. Runtime varies by machine.',
'10,368 个隐藏点，含最后拒填的位置。数值越低越好。均值、中位数和法向绝对误差按缺口汇总。P95 和最大值按单点统计。时间为每个缺口的 CPU 毫秒中位数，不含文件读写，Recto 含几何检查。')}</p>
{by_scroll}
<div class="note"><h3>{txt('How the holdout works','怎样做留出测试')}</h3><p>{txt('The development set used 144 masks on PHerc0139 and PHerc0814. Four real footprints from PHerc0814 cover 15, 38, 60 and 103 positions. Each was rotated and placed 16 times per reserved scroll. Masks are disjoint. Adjacent context can overlap. The reference is an existing trace with its own errors. A missing region in the wild may be much harder.',
'用 PHerc0139 和 PHerc0814 的 144 处遮挡选定参数。取 PHerc0814 上 4 个真实缺口的形状，分别覆盖 15、38、60、103 点，在每个新卷上旋转并放置各 16 次。隐藏点互不重复，周围的上下文可能重叠。已有描线也有误差，真实缺口往往更难。')}</p></div>
<h2>{txt('What the filter catches','筛查能拦下什么')}</h2>
<p>{txt('The filter set aside all 22 gaps whose mean errors exceeded two voxels. One of the 106 retained regions still had a 5.64-voxel point error. The mean model uncertainty has a Spearman rank correlation of 0.875 with observed gap error here. It is a ranking cue, with no guaranteed coverage.',
'平均误差超过 2 个体素的 22 处全部被挡下。106 处保留区域中，仍有一处的单点误差达到 5.64 个体素。模型不确定度与实际缺口误差的秩相关系数为 0.875，只用来排序，不保证准确。')}</p>
<div class="chart"><div class="legend"><b class="review">{txt('For review','供复核')}</b><b class="warn">{txt('Hold empty','保留空白')}</b></div>{scatter(test_rows)}</div>
<details><summary>{txt('All methods on exactly the same 106 retained masks','同一批 106 处保留样例上的全部方法')}</summary>{comparison('review')}<p>{txt('These masks are selected by Recto. Compare controls on the full set first. The retained group is easier and has a different scroll mix.','筛选由 Recto 完成。优先比较全体结果，这个子集更容易，古卷构成也不同。')}</p></details>
<details><summary>{txt('What would have happened on the 86 skipped masks?','若强行填补另外 86 处会怎样？')}</summary>{comparison('skipped')}</details></section>
'''
    doc+=f'''
<section id="checks"><p class="over">02　/　{txt('CT evidence','CT 对照')}</p><h2>{txt('The same crop, surface comparisons','相同位置的多种表面重建')}</h2>
<p>{txt('Top row shows intensity sampled on a local surface patch. Black cells lack a complete quad. Bottom row shows one XY section of the same scan. The line is the intersection of that surface with the section. Toggle overlays in the navigation. The same intensity window applies across each row.',
'上排是沿表面采样的 CT 强度，没有完整网格的地方留黑。下排是同一份扫描的 XY 切片，叠加线是各个网格与切片的交线。顶部可以隐藏线条。每组图使用相同的灰度范围。')}</p>
<p class="fine">{txt('Shown for each reserved scroll are position 32 of 64 by increasing mean error and the largest mean error. An additional panel shows the largest retained point error. Selection used the directional method alone. Values below each column are whole-gap mean errors. Each small window spans eight grid intervals and may show part of a larger gap.',
'每卷按方向性方法的平均误差从低到高排序，展示第 32 个和误差最大的一个，另列出保留样例中单点误差最大的一处。图下为整个缺口的平均误差。小窗覆盖 8 个网格间隔，可能只显示缺口的一部分。')}</p>
{by_kind(['median','max','peak'])}</section>
<section id="actual"><p class="over">03　/　{txt('Original holes','未人为遮挡')}</p><h2>{txt('Six proposals, all unresolved','六处候选，均需核实')}</h2>
<p>{txt('Eight-neighbor connectivity on the five original meshes identified 73 enclosed gaps. Six passed geometry checks, spanning 65 positions. The other 67 remained empty. Comparing normal-direction profiles against a median from the first surrounding ring cannot identify a sheet by itself.',
'五份原始网格按八方向连通识别出 73 处封闭缺口。6 处共 65 点通过几何筛查，另外 67 处保留空白。沿法向比较候选点与边界中位灰度曲线，单靠相关性无法确认纸层。')}</p>
{evidence}
<p class="fine">{txt('Each row gives the median zero-shift correlation with the local boundary template. Observed boundary controls exclude themselves. The median absolute shift maximizes correlation on a 33-voxel profile within ±12 voxels. 32 of 65 proposed sites and 50 of 102 boundary controls have best shifts greater than four voxels. This test did not move any points.',
'以周围边界灰度曲线的中位数为模板。每个边界对照点从模板中排除自身。表中是零位移相关系数的中位数，和在正负 12 体素内用 33 点剖面寻找最佳匹配时位移绝对值的中位数。候选点 32/65、边界点 50/102 的最佳位移大于 4。检查过程没有移动任何点。')}</p>
{by_kind(['natural'])}</section>
<section id="terms"><p class="over">04　/　{txt('Interpretation and credit','说明与引用')}</p><h2>{txt('Research use only','仅供研究')}</h2>
<p>{txt('No ink or text was inferred. The visual evidence is local and sampled from CT. The geometry model cannot detect all tears, overlaps or sheet switches. A smooth candidate can cross layers. Inspect the full volume and related meshes in VC3D before accepting anything.',
'本实验未识别墨迹或推测文字。图像来自局部 CT 采样。几何模型无法排除撕裂、重叠或跨层。即使表面看起来平滑，也需在 VC3D 查看完整体积和相邻网格后再决定是否采用。')}</p>
<p>{txt('Data from the Vesuvius Challenge. Changes include synthetic occlusion, geometric interpolation, local CT sampling, contrast windows and section overlays. The data and derived illustrations are separate from the MIT code.','数据来自 Vesuvius Challenge。处理包括人为遮挡、几何插值、局部 CT 采样、灰度范围和剖面交线。图像与数据许可独立于 MIT 代码。')}</p>
<p class="credit">{CREDIT}</p><p class="credit">EduceLab-Scrolls · Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., &amp; Seales, W. B. (2023). <a href="https://doi.org/10.48550/arXiv.2304.02084">Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT</a>. See dataset terms for legacy assets.</p>
<p><a href="https://scrollprize.org/data">{txt('Source and terms','数据和许可')}</a>　<a href="https://creativecommons.org/licenses/by-nc/4.0/">CC BY-NC 4.0</a>　<a href="https://scrollprize.org/2026_open_problems">{txt('Open problems','公开难题')}</a></p>
<p class="fine">{txt('Independent experiment, AI-assisted. No institutional endorsement or prize is claimed. A reproducible recipe and data digests accompany the source archive.','独立实验，AI 辅助。尚无主办方认可或奖金。源码包内附复现步骤与数据校验值。')}</p></section></main></body></html>'''
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(doc,encoding='utf8')
    print(out.name,len(doc.encode('utf8')),'bytes')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--records',type=Path,default=ROOT/'reports')
    p.add_argument('--panels',type=Path,default=ROOT/'run/panels')
    p.add_argument('--out',type=Path,default=ROOT/'run/Recto-Report.html')
    opt=p.parse_args()
    main(opt.records,opt.panels,opt.out)
