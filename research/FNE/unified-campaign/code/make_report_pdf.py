"""Render a session report (simple text: '# ' title, '## ' heading, '- ' bullet, blank-line paragraphs) to PDF.
Usage: python3 make_report_pdf.py report.txt out.pdf"""
import sys, re
from reportlab.lib.pagesizes import letter
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, ListFlowable, ListItem
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
F = '/usr/share/fonts/truetype/dejavu/'
pdfmetrics.registerFont(TTFont('DV', F+'DejaVuSans.ttf')); pdfmetrics.registerFont(TTFont('DVB', F+'DejaVuSans-Bold.ttf'))
from reportlab.pdfbase.pdfmetrics import registerFontFamily
registerFontFamily('DV', normal='DV', bold='DVB', italic='DV', boldItalic='DVB')
ss = getSampleStyleSheet()
body = ParagraphStyle('b', parent=ss['BodyText'], fontName='DV', fontSize=10, leading=14)
h1 = ParagraphStyle('h1', parent=ss['Title'], fontName='DVB', fontSize=16, leading=20)
h2 = ParagraphStyle('h2', parent=ss['Heading2'], fontName='DVB', fontSize=12, leading=16, spaceBefore=8)
def esc(s):
    s = s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
    return re.sub(r'\*\*(.+?)\*\*', r'<b>\1</b>', s)
def build(src, out):
    lines = open(src, encoding='utf-8').read().split('\n'); flow = []; para = []; bullets = []
    def flush():
        nonlocal para, bullets
        if para: flow.append(Paragraph(esc(' '.join(para)), body)); flow.append(Spacer(1, 4)); para = []
        if bullets:
            flow.append(ListFlowable([ListItem(Paragraph(esc(b), body), leftIndent=12) for b in bullets], bulletType='bullet', start='•', leftIndent=12)); flow.append(Spacer(1, 4)); bullets = []
    for ln in lines:
        if ln.startswith('# '): flush(); flow.append(Paragraph(esc(ln[2:]), h1))
        elif ln.startswith('## '): flush(); flow.append(Paragraph(esc(ln[3:]), h2))
        elif ln.startswith('- '):
            if para: flush()
            bullets.append(ln[2:])
        elif not ln.strip(): flush()
        else:
            if bullets: flush()
            para.append(ln.strip())
    flush()
    SimpleDocTemplate(out, pagesize=letter, leftMargin=54, rightMargin=54, topMargin=54, bottomMargin=54,
                      title=open(src, encoding='utf-8').readline().lstrip('# ').strip()).build(flow)
if __name__ == '__main__': build(sys.argv[1], sys.argv[2])
