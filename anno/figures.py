"""Render figures and tables from the same immutable selection."""
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from PySide6.QtCore import Qt,QRectF,QSize,QPointF
from PySide6.QtGui import (QColor,QFont,QPainter,QImage,QPageSize,QPageLayout,QPdfWriter)
from PySide6.QtSvg import QSvgGenerator


@dataclass
class Figure:
    key:str
    title:str
    description:str
    axis:str
    headers:tuple
    rows:list
    # label, x, bubble count, FDR or None, GO aspect
    points:list


def data(records,results,key='summary',top=12,aspect='',ko=False,significant=True):
    def t(k,e):
        return k if ko else e
    n=len(records)
    if not n:
        raise ValueError('Empty report / 빈 결과')
    axis=t('단백질 수','Proteins')
    desc=t(f'전체 단백질 {n:,}개',f'All {n:,} proteins')
    if key=='annotations':
        headers=('ID','target','mapping','accepted','hit','identity_pct','qcov_pct','evalue','product',
                 'go','domains','InterPro','IPR_GO','method','edited')
        def num(x):
            return float(x) if x else None
        rows=[(r.query,r.mapping.target,r.mapping.state,int(r.accepted),r.hit,num(r.identity),num(r.coverage),
               num(r.evalue),r.product,','.join(r.go),','.join(r.domains),','.join(r.interpro_ids),
               ','.join(r.interpro_go),r.method,int(r.edited)) for r in records]
        return Figure(key,t('전체 단백질 주석','Protein annotations'),desc,'',headers,rows,[])
    if key in ('slim','enrichment'):
        result=results[key]
        slim=key=='slim'
        title='GO Slim' if slim else 'GO enrichment'
        info=result.info
        rows=[r for r in result.rows if (not aspect or r[1]==aspect) and
              (slim or not significant or r[10])]
        rows.sort(key=(lambda r:(-r[3],r[0])) if slim else (lambda r:(r[9],r[8],-r[7],r[0])))
        if slim:
            desc+=f'   ·   {info["subset"]}'
        else:
            axis=t('농축 배수','Fold enrichment')
            desc=f'Fisher  ·  BH  ·  n = {info["study"]:,} / N = {info["background"]:,}  ·  {info["unit"]}'
            if significant:
                desc+=f'  ·  FDR ≤ {info["alpha"]:g}'
        points=[(f'{r[0]}   {r[2]}',r[3] if slim else r[7],r[3],None if slim else r[9],r[1])
                for r in rows[:top]]
        return Figure(key,title,desc,axis,result.columns,rows,points)
    if key=='summary':
        title=t('기능 주석 현황','Functional annotation')
        desc+=t('   ·   범주 간 중복 포함','   ·   Categories may overlap')
        values=[(t('전체 단백질','All proteins'),n),
                (t('서열 검색 일치','Sequence hit'),sum(bool(r.hit) for r in records)),
                ('Pfam',sum(bool(r.domains) for r in records)),
                ('InterPro ID',sum(bool(r.interpro_ids) for r in records)),
                (t('GO 주석','GO assigned'),sum(bool(r.go) for r in records)),
                (t('기능명 보유','Product name'),sum(bool(r.product) for r in records)),
                (t('후보 없음','No candidate'),sum(not r.available for r in records)),
                (t('채택','Accepted'),sum(r.accepted for r in records)),
                (t('GFF3 반영 대상','Eligible for GFF3'),sum(r.accepted and r.mapping.state=='matched' for r in records))]
    elif key=='overlap':
        title=t('병합 전 GO와 InterProScan GO','Previous GO and InterProScan GO')
        values=[]
        for i,name in enumerate([t('둘 다 없음','Neither'),t('병합 전만','Previous only'),
                                 t('InterProScan만','InterProScan only'),t('양쪽 모두','Both sources')]):
            values.append((name,sum(int(bool(r.original_go if r.original_go is not None else r.go))
                                    +2*int(bool(r.interpro_go))==i for r in records)))
    elif key=='review':
        title=t('병합 전 GO 근거 검토','GO evidence before merging')
        labels=[t('근거 평가 없음','Not assessed'),t('검토 표시 없음','No review flag'),t('검토 필요','Flagged for review')]
        buckets=[0]*3
        for r in records:
            score=r.policy in ('c','d') and r.scores
            buckets[1+int(any(e.level=='review' for e in score)) if score else 0]+=1
        values=list(zip(labels,buckets))
    else:
        identity=key=='identity'
        title=t('서열 일치율 분포','Sequence identity') if identity else t('E-value 분포','E-value distribution')
        raw=[float(r.identity if identity else r.evalue) for r in records if r.hit and (r.identity if identity else r.evalue)]
        n=len(raw)
        desc=t(f'일치 결과가 있는 단백질 {n:,}개',f'{n:,} proteins with a reported hit')
        if identity:
            labels=[f'{i}–<{i+10}%' for i in range(0,90,10)]+['90–100%']
            buckets=[0]*10
            for x in raw:
                buckets[min(9,int(x//10))]+=1
        else:
            bounds=[0.,1e-100,1e-50,1e-20,1e-10,1e-5]
            labels=['0']+[f'({a:g}, {b:g}]' for a,b in zip(bounds,bounds[1:])]+['> 1e-5']
            buckets=[0]*len(labels)
            for x in raw:
                buckets[sum(x>b for b in bounds)]+=1
        values=list(zip(labels,buckets))
    rows=[(s,k,n,round(100*k/n,5) if n else None) for s,k in values]
    return Figure(key,title,desc,axis,('category','proteins','denominator','percent'),rows,
                  [(s,k,0,None,'') for s,k in values] if n else [])


PALETTES=[('#08786F','#306FA8','#BD6627'),('#0072B2','#D55E00','#009E73'),('#34465C','#707E90','#929DA9')]


def paint(device,fig,width,height,font='',palette=0,clear=False):
    p=QPainter(device)
    try:
        p.setRenderHint(QPainter.Antialiasing)
        p.scale(width/1000,height/(199+len(fig.points)*40))
        if not clear:
            p.fillRect(QRectF(0,0,1000,199+len(fig.points)*40),QColor('white'))
        ink='#142E43'
        muted='#475F73'
        def text(x,y,w,s,size=17,color=ink,bold=False,right=False):
            f=QFont(font) if font else QFont()
            f.setPixelSize(size)
            f.setBold(bold)
            p.setFont(f)
            p.setPen(QColor(color))
            flag=Qt.AlignRight if right else Qt.AlignLeft
            p.drawText(QRectF(x,y-21,w,42),flag|Qt.AlignVCenter,p.fontMetrics().elidedText(str(s),Qt.ElideRight,int(w)))
        text(26,34,940,fig.title,29,bold=True)
        text(27,70,945,fig.description,17,muted)
        colors=PALETTES[palette]
        dots=fig.key=='enrichment'
        go=dots or fig.key=='slim'
        left=485 if go else 267
        end=878
        bottom=100+40*len(fig.points)
        high=max([x[1] for x in fig.points]+[0.01 if dots else 1])
        unit=10**math.floor(math.log10(high/4))
        step=next(v*unit for v in (1,2,2.5,5,10) if v*unit>=high/4)
        if not dots:
            step=math.ceil(step)
        maximum=step*4
        for i in range(5):
            x=left+(end-left)*i/4
            p.setPen(QColor('#DFE6EA'))
            p.drawLine(QPointF(x,100),QPointF(x,bottom))
            text(x-23,bottom+18,85,f'{i*step:g}',16,muted)
        max_k=max([r[2] for r in fig.points]+[1])
        for i,(label,value,k,fdr,asp) in enumerate(fig.points):
            y=120+i*40
            x=left+value/maximum*(end-left)
            color=colors[{'BP':0,'MF':1,'CC':2}.get(asp,0)]
            if go:
                text(26,y,39,asp,16,color,True)
            if go:
                goid,_,term=label.partition('   ')
                text(68,y,105,goid,15)
                f=QFont(font) if font else QFont()
                f.setPixelSize(15)
                p.setFont(f)
                fm=p.fontMetrics()
                first,rest=term,''
                while fm.horizontalAdvance(first)>295 and ' ' in first:
                    first,word=first.rsplit(' ',1)
                    rest=(word+' '+rest).strip()
                text(178,y-9 if rest else y,298,first,15)
                if rest:
                    text(178,y+9,298,rest,15)
            else:
                text(26,y,left-43,label,19)
            if dots:
                radius=14*math.sqrt(k/max_k) if k else 0
                p.setPen(QColor(color))
                p.setBrush(QColor(color))
                p.drawEllipse(QPointF(x,y),max(radius,1.5),max(radius,1.5))
                text(899,y,80,f'{fdr:.2g}',16,ink,right=True)
            else:
                p.fillRect(QRectF(left,y-10,x-left,20),QColor(color))
                text(889,y,89,f'{value:,}',18,ink,True,True)
        if dots:
            text(897,89,82,'FDR',15,muted,True,True)
        text(left-4,bottom+54,476,fig.axis,18,ink,True)
        if dots:
            text(26,bottom+54,119,'k  (study)',16,muted)
            for idx,num in enumerate(sorted({max(1,round(max_k*prop)) for prop in (.1,.5,1)})):
                p.setBrush(QColor(muted))
                p.setPen(QColor(muted))
                rad=14*math.sqrt(num/max_k)
                p.drawEllipse(QPointF(144+idx*105,bottom+54),rad,rad)
                text(165+idx*105,bottom+54,75,f'{num:,}',16,muted)
        if go:
            for i,tag in enumerate(('BP','MF','CC')):
                text(730+i*82,bottom+54,75,'■  '+tag,16,colors[i],True)
    finally:
        p.end()


def render(fig,path=None,mm=180,dpi=300,font='',palette=0,clear=False):
    if not fig.points:
        raise ValueError('No data / 표시할 자료가 없습니다.')
    ext=Path(path).suffix.lower() if path else ''
    h=mm*(199+40*len(fig.points))/1000
    wpx=round(mm/25.4*dpi) if path else 1200
    hpx=round(h/mm*wpx)
    if ext=='.svg':
        device=QSvgGenerator()
        device.setFileName(str(path))
        device.setTitle(fig.title)
        device.setResolution(dpi)
        device.setSize(QSize(wpx,hpx))
        device.setViewBox(QRectF(0,0,wpx,hpx))
        paint(device,fig,wpx,hpx,font,palette,clear)
    elif ext=='.pdf':
        from PySide6.QtCore import QSizeF,QMarginsF
        pdf=QPdfWriter(str(path))
        pdf.setResolution(dpi)
        pdf.setPageSize(QPageSize(QSizeF(mm,h),QPageSize.Millimeter,'Figure',QPageSize.ExactMatch))
        pdf.setPageMargins(QMarginsF(0,0,0,0),QPageLayout.Millimeter)
        paint(pdf,fig,pdf.width(),pdf.height(),font,palette,clear)
    else:
        if wpx*hpx>80000000:
            raise ValueError('Reduce width, DPI or number of terms / 폭, DPI 또는 표시 수를 줄이세요.')
        im=QImage(wpx,hpx,QImage.Format_ARGB32_Premultiplied)
        im.fill(Qt.transparent)
        im.setDotsPerMeterX(round(dpi/.0254))
        im.setDotsPerMeterY(round(dpi/.0254))
        paint(im,fig,wpx,hpx,font,palette,clear)
        if not path:
            return im
        if not im.save(str(path)):
            raise OSError('Image write failed / 이미지 저장 실패')


EXCEL_CELL = 32767
EXCEL_ROWS = 1048576


def separate_members(fig):
    # Only ID columns have a defined one-to-many interpretation.
    for field in ('IDs','study_IDs'):
        if field in fig.headers:
            col=fig.headers.index(field)
            if any(len(r[col])>EXCEL_CELL for r in fig.rows):
                return col
    return None


def _excel_results(book,fig,check):
    def header_sheet(name,fields):
        sh=book.add_worksheet(name)
        sh.freeze_panes(1,1)
        sh.write_row(0,0,fields,header)
        sh.set_row(0,23)
        for i,col in enumerate(fields):
            sh.set_column(i,i,48 if col in ('term','category','product','IDs','study_IDs','go','ID','members') else 18)
        return sh
    def valid(row):
        if any(isinstance(s,str) and len(s)>EXCEL_CELL for s in row):
            raise ValueError('Excel cell limit exceeded. Use TSV / Excel 셀 한도를 초과했습니다. TSV를 선택하세요.')
    if len(fig.rows)>=EXCEL_ROWS:
        raise ValueError('Too many rows. Use TSV / Excel 행 한도를 초과했습니다. TSV를 선택하세요.')
    header=book.add_format(dict(bold=True,bg_color='#164659',font_color='white'))
    columns=list(fig.headers)
    split=separate_members(fig)
    if split is not None:
        count=columns.index('proteins' if columns[split]=='IDs' else 'k')
        go=columns.index('GO')
        columns[split]='members'
    sheet=header_sheet('Results',columns)
    plot_rows=[]
    index=part=0
    members=None
    for i,record in enumerate(fig.rows,1):
        check()
        row=list(record)
        if split is not None:
            ids=row[split].split(',') if row[split] else []
            if len(ids)!=int(row[count]) or any(not x for x in ids):
                raise ValueError('Ambiguous ID list, use TSV / ID 구분이 모호합니다. TSV를 선택하세요.')
            references=[]
            for ident in ids:
                if members is None or index>=EXCEL_ROWS-1:
                    if members is not None:
                        members.autofilter(0,0,index,1)
                    part+=1
                    index=0
                    members=header_sheet('Members' if part==1 else f'Members_{part}',('GO','ID'))
                if not references or references[-1]!=members.name:
                    references.append(members.name)
                index+=1
                if not index%4096:
                    check()
                valid([ident])
                members.write_row(index,0,[row[go],ident])
            row[split]=', '.join(references)
        valid(row)
        sheet.write_row(i,0,row)
        if i<=len(fig.points):
            plot_rows.append(row)
    if members is not None:
        members.autofilter(0,0,index,1)
    sheet.autofilter(0,0,len(fig.rows),len(columns)-1)
    if plot_rows:
        note=book.add_worksheet('Figure')
        note.set_column(0,0,21)
        note.set_column(1,len(columns)-1,20)
        if 'term' in columns:
            x=columns.index('term')
            note.set_column(x,x,52)
        note.write_column(0,0,[fig.title,fig.description,fig.axis])
        note.write_row(4,0,columns,header)
        for i,row in enumerate(plot_rows,5):
            note.write_row(i,0,row)


def table(path,fig,cancel=lambda:False):
    from .engine import check
    def rows():
        for r in fig.rows:
            check(cancel)
            yield list(r)
    if str(path).lower().endswith('.xlsx'):
        from xlsxwriter import Workbook
        with Workbook(str(path),dict(constant_memory=True,strings_to_formulas=False,strings_to_urls=False)) as book:
            _excel_results(book,fig,lambda:check(cancel))
    else:
        with open(path,'w',encoding='utf-8-sig',newline='') as f:
            writer=csv.writer(f,delimiter=',' if str(path).lower().endswith('.csv') else '\t')
            writer.writerow(fig.headers)
            for r in rows():
                writer.writerow(["'"+s if isinstance(s,str) and s.startswith(('=','+','-','@')) else s for s in r])
