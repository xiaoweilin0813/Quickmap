"""Shared-axis VISTA plates. Coordinates stay in reference base pairs."""
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator, FuncFormatter
import numpy as np

from .figure_style import FIG_WIDTH_IN as W, wrap_text, measure_text
from . import figure_vista as vista

INK = '#24323E'
GREY = '#52616B'
UTR = '#A1AFBB'


def _merged(intervals, lo, hi):
    spans = []
    for start, end in sorted(intervals):
        u, v = max(lo,start), min(hi,end)
        if v <= u: continue
        if spans and u <= spans[-1][1]:
            spans[-1] = (spans[-1][0], max(spans[-1][1],v))
        else:
            spans.append((u,v))
    return spans


def _models(ax, labels, target, lo, hi, height, split_cds=False):
    """Draw the union of annotated exons. Place chevrons only in free intronic space."""
    ax.set(xlim=(lo, hi), ylim=(0, height))
    ax.axis('off')
    dx = (hi-lo) / (W * ax.get_position().width)
    features = set()
    for cx, level, name, gene in labels:
        selected = gene.get('is_target') or name == target.get('gene_key')
        a, b = max(lo, gene['start']), min(hi, gene['end'])
        ax.text(cx, .31+.16*level, name, ha='center', va='bottom', color=INK,
                fontstyle='italic', fontsize=8.2, weight='bold' if selected else 'normal')
        if selected:
            ax.plot([a,a,b,b], [.231,.259,.259,.231], lw=.46, color=INK)
        ax.plot([a,b], [.15,.15], color=INK, lw=.55, solid_capstyle='butt')
        spans = _merged(gene.get('exons') or [],lo,hi)
        coding = gene.get('cds') if split_cds else None
        cursor = a
        direction = {'+':1, '-':-1}.get(gene.get('strand'))
        for u, v in spans+[(b,b)]:
            span = (u-cursor)/dx
            if direction and span > .082:
                n = max(1, round(span/.29))
                for point in np.linspace(cursor,u,n+2)[1:-1]:
                    off = .020*dx*direction
                    ax.plot([point-off,point+off,point-off], [.176,.15,.124], lw=.55, color=INK)
            if v>u and coding:
                # CDS in any isoform takes precedence. Do not extend short CDS to a minimum pixel width.
                edge = u
                for x, y in _merged(coding,u,v)+[(v,v)]:
                    if edge < x:
                        ax.add_patch(Rectangle((edge,.12),x-edge,.06,facecolor=UTR,edgecolor='none',snap=False,zorder=3))
                        features.add('UTR')
                    if x < y:
                        ax.add_patch(Rectangle((x,.095),y-x,.11,facecolor=INK,edgecolor='none',snap=False,zorder=3))
                        features.add('CDS')
                    edge = y
            elif v>u:
                ax.add_patch(Rectangle((u,.095),v-u,.11, facecolor=INK, edgecolor=INK, lw=.22))
            cursor = v
    return features


def _query_caption(query, width, size):
    """Label the extracted assembly interval, including in reference zooms."""
    if not isinstance(query, dict): return ['']
    chrom, start, end = (query.get(k) for k in ('chrom','start','end'))
    if not isinstance(chrom, str) or not chrom.strip(): return ['']
    if type(start) is not int or type(end) is not int or not 0 <= start < end: return ['']
    prefix, span = chrom.strip()+':', f'{start+1:,}–{end:,}'
    if measure_text(prefix+span,size) <= width: return [prefix+span]
    return wrap_text(prefix,width,size) + wrap_text(span,width,size)


def plate(plt, species, key, lv, tracks, qc=False, full=False):
    ref, c = lv['reference'], lv['conservation']
    lo, hi = ref.get('plot_start',ref['start']), ref.get('plot_end',ref['end'])
    if hi <= lo: raise ValueError('reference plot interval must have positive length')
    target = ref.get('target') or {}
    keys = set(ref.get('plot_genes') or [key])
    genes = [g for g in ref.get('genes',[]) if g.get('gene_key') in keys]
    if not genes and target.get('start') is not None: genes = [target]
    threshold, window, step = float(c.get('threshold',70)), int(c.get('window',100)), c.get('step')
    ymin = 0 if full or threshold < 50 else 50
    profiles = [vista._profile(t,ref,c) for t in tracks]
    names = [str(t.get('label') or t.get('species') or 'query') for t in tracks]
    note = lv.get('figure_note') or c.get('source_label') or ''
    synthetic = note == 'SYNTHETIC DATA'
    paper = bool(lv.get('annotation_name')) and not synthetic and not qc
    n = len(names)
    left = max(.18, min(.285, .095+max(measure_text(x,8.) for x in names)/W))
    if lv.get('annotation_name'):
        left = max(left, .29)
    width = .972-left
    sub_size = 5.6 if paper else 6.1
    rows = []
    for name, track in zip(names,tracks):
        if paper:
            sub = _query_caption(track.get('query'),(left-.080)*W,sub_size)
        else:
            sub = wrap_text(track.get('subtitle') or ('QC control' if qc else ''),(left-.091)*W,sub_size)
        rows.append((wrap_text(name,(left-.094)*W,8.1),sub))
    labels,level = vista._model_labels(genes,lo,hi,width*W,8.4)
    header = .09 if not note or synthetic else .21
    mh = .47+level*.16
    h = max(.61 if n>=3 else .79 if n==2 else 1.04,
            max(.134*len(a)+.115*len(b) for a,b in rows)+.12)
    gap = .127
    first = header+mh+.055
    end = first+n*h+(n-1)*gap
    height = end+.46 if paper else end+.84 if not synthetic else end+.77
    fig = plt.figure(figsize=(W,height),dpi=180)
    def text(x,y,s,size=7,color=INK,**kw):
        return fig.text(x,1-y/height,s,va='center',fontsize=size,color=color,**kw)
    def axis(y,depth):
        return fig.add_axes([left,1-(y+depth)/height,width,depth/height])
    annotation = lv.get('annotation_name')
    if annotation:
        text(.018,header+mh-.37,annotation,7.5,weight='bold',style='italic')
        if not paper:
            text(.018,header+mh-.18,'Reference annotation',6.2,GREY)
    else:
        text(.018,header+mh-.37,'Reference',7.6,weight='bold')
        text(.018,header+mh-.18,'Gene models',6.2,GREY)
    if note:
        text(.972,.087,note,6.1,'#80685B' if synthetic else GREY,ha='right',weight='bold' if synthetic else 'normal')
    features = _models(axis(header,mh),labels,target,lo,hi,mh,split_cds=paper)
    if paper:
        for i,(feature,color,depth) in enumerate([('CDS',INK,.077),('UTR',UTR,.042)]):
            if feature not in features: continue
            x, y = .018+i*.076, header+mh-.155
            fig.add_artist(Rectangle((x,1-(y+depth/2)/height),.020,depth/height,
                                     facecolor=color,edgecolor='none',transform=fig.transFigure))
            text(x+.026,y,feature,6.7,GREY)
    metric = vista.METRIC_LABELS['score'] if n>1 and not paper else 'Conservation (%)'
    size = min(6.7, 6.7*(end-first+.34)/measure_text(metric,6.7))
    text(left-.049,(first+end)/2,metric,size,GREY,rotation=90,ha='center')
    flags = {'fill_alpha':.94}
    for i, ((label, sub), profile) in enumerate(zip(rows,profiles)):
        y = first+i*(h+gap)
        mid = y+h/2
        has_sub = bool(''.join(sub))
        if tracks[i].get('role') == 'query' and i and tracks[i-1].get('role') == 'reference':
            from matplotlib.lines import Line2D
            pos = 1-(y-gap/2)/height
            fig.add_artist(Line2D([.018,left-.087],[pos,pos],color='#AFBCC5',lw=.6,transform=fig.transFigure))
        text(.018,mid-(.081+.05*(len(sub)-1) if has_sub else 0),'\n'.join(label),7.5,weight='bold',
             style='italic' if tracks[i].get('role')=='reference' else 'normal')
        if has_sub:
            text(.018,mid+.081+.063*(len(label)-1),'\n'.join(sub),sub_size,GREY)
        ax = axis(y,h)
        if profile is None:
            ax.set(xlim=(lo,hi),ylim=(ymin,100),xticks=[],yticks=[])
            ax.spines[['left','top','right']].set_visible(False)
            ax.text(.5,.5,'No usable conservation profile',ha='center',color=GREY,transform=ax.transAxes)
        else:
            x,score,cov,gaps = profile
            info = vista._draw_pub_track(ax,x,score,cov,window,lo,hi,genes,target,
                threshold=threshold,gap_ranges=gaps,style='journal',sample_step=step,
                fill_alpha=flags['fill_alpha'],ymin=ymin,filtered=tracks[i].get('filtered',False))
            if tracks[i].get('filtered') and info.pop('has_unknown'):
                flags['has_filtered'] = True
            flags.update({k:True for k,v in info.items() if k.startswith('has_') and v})
            dust = tracks[i].get('dust_sensitive')
            if dust is not None:
                for a,b in vista._segments(dust & (x>=lo) & (x<hi)):
                    ax.plot([max(lo,x[a]-step/2),min(hi,x[b-1]+step/2)],[.025,.025],
                            color='#8C62A3',lw=1.4,solid_capstyle='butt',transform=ax.get_xaxis_transform())
                    flags['has_dust'] = True
            ax.tick_params(axis='y',labelsize=6.5,colors=GREY)
    if paper:
        from .fig_utils import draw_scale_bar
        ax.set_xticks([])
        draw_scale_bar(ax,lo,hi,y_frac=-.305/h,label_size=6.8)
        flags['paper'] = True
        vista._report_legend(fig,flags,end+.185,threshold,'journal')
        return fig
    unit, suffix = (1000000.,'Mb') if hi-lo>=500000 else (1000.,'kb') if hi-lo>=1000 else (1.,'bp')
    ticks = MaxNLocator(nbins=7,steps=[1,1.2,1.5,2,2.5,5,10]).tick_values(0,hi-lo)
    ax.set_xticks([lo+t for t in ticks if 0<=t<=hi-lo])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_: '%g'%((x-lo)/unit)))
    ax.tick_params(axis='x', length=0,pad=6.5,labelsize=6.6,colors=GREY)
    xlabel = 'Illustrative reference position (kb)' if synthetic else 'Reference position (%s from %s %s)' % (suffix,ref.get('chrom',''),format(lo,','))
    text(left+width/2,end+.255,xlabel,7.,ha='center')
    if not synthetic:
        sampling = '%d bp window'%window + ('  ·  %g bp step'%step if step else '')
        source = lv.get('journal_caption') or vista._species_display(species)
        if n == 1: source += '  ·  reference-normalized score'
        text(.5,end+.407,source+'  ·  '+sampling+'  ·  threshold %g%%'%threshold,6.1,GREY,ha='center')
    vista._report_legend(fig,flags,end+.54,threshold,'journal')
    return fig
