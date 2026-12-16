from reportlab.platypus import SimpleDocTemplate, Paragraph
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib import colors
from html import escape
b=ParagraphStyle('b',fontName='Helvetica',fontSize=10,leading=14.2,spaceAfter=10,textColor=colors.HexColor('#1c3445'))
h=ParagraphStyle('h',parent=b,fontName='Helvetica-Bold',fontSize=13,leading=17,spaceBefore=5,spaceAfter=4)
big=ParagraphStyle('big',parent=h,fontSize=20,leading=24,spaceAfter=11)
story=[Paragraph('CP256 | Net defocusing without negative ordinary density',big),Paragraph('Levario Ramirez | 16 December 2026 | Fixed-background result',b)]
def add(name,s):story.extend([Paragraph(escape(name),h),Paragraph(escape(s),b)])
add('What changed','The previous example developed negative ordinary energy density during the pulse. Two independent free fermion fields now show that it is not necessary for this effect in flat spacetime: total ordinary density stays positive at every finite radius throughout the tested time, yet accumulated incoming null stress becomes negative over a band of paths. The two fields contribute separately to the stress tensor.')
add('What was proven','Both fields contain only positive-frequency modes. Exact polynomial checks establish the total dominant energy condition at launch. Two directed-rounding implementations agree on a continuum check over an all-radius slab up to t=1.902, using 941,398 cells after compactification. On incoming paths with launch radii 4.999–5.001 and stopping fractions 0.3799–0.3801, the signed integrated null stress lies between -0.021384 and -0.016672. Independent original-tensor integration agrees at the central path.')
add('A useful limit and an exception','For the previous launch radius and stopping fraction, six ordinary-density checks suffice to prove a positive incoming budget in the original eight-width family. Two single-pair witnesses at different launch radii evade that restriction with positive ordinary density along their full tested ray histories, but they still have negative density elsewhere. The two-field construction removes that off-path problem over its tested time.')
add('What this does not prove','Ordinary density here means what static Minkowski observers measure, not what every boosted observer measures. No gravity is evolved. The full centerward budget becomes positive again in independent quadrature. The nominal first-order gain at a weak initial compactness proxy of 0.1 is about 0.011% of a unit slope. This is a small benchmark, not a light-ray reversal or a mechanism for sustained expansion.')
add('Next experiment','Place the two-field profile into constraint-consistent curved initial data. Check that total ordinary density stays nonnegative and that the small gain survives the actual affine focusing ledger under mesh refinement. The result needs to survive that test before increasing the field strength.')
story.append(Paragraph('Proofs, rational data and an offline ZIP accompany this report. Primary literature: Ventrella–Choptuik (gr-qc/0304007), Hayward (gr-qc/9408002), Vandenberghe–Boyd (semidefinite programming).',b))
doc=SimpleDocTemplate('CP256-technical.pdf',pagesize=(612,792),leftMargin=49,rightMargin=49,topMargin=47,bottomMargin=48,title='CP256 | Net defocusing without negative ordinary density',author='Levario Ramirez')
def footer(cv,d):
 cv.setStrokeColor(colors.HexColor('#c4d0d6'));cv.line(49,39,563,39);cv.setFont('Helvetica',8);cv.drawString(49,26,'CP256 | EXACT FIXED-BACKGROUND CERTIFICATES');cv.drawRightString(563,26,str(d.page))
doc.build(story,onFirstPage=footer,onLaterPages=footer)
