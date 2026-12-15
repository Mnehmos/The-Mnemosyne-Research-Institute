# Reproduce CP222
Requires Python, NumPy and SciPy. Run bash replay.sh. The benchmark uses no
network, actual star measurements, or data files beyond the supplied code.
The replay first checks the packaged file SHA256s, then reruns the three signed
angular modes with weak/zero controls and compares all recorded powers,
coefficients and normalization checks. Local versions are in ENVIRONMENT.txt.
Control wavepacket is independently normalized by signed-energy quadrature;
first Born is transported simultaneously with the exact finite matrix
evolution, but frozen at the initial interaction-picture packet. Independent
physical output probes are held outside the spectral grid except for the two
explicit reconstruction checks. The strong-drive energy moment is not expected
to be conserved. For rebuilt PDF see make_pdf.sh, which needs Pandoc/XeLaTeX and
system Latin Modern and DejaVu fonts; the research replay needs neither.
