"""why a signal with good odds is not on the list (decided by hand from tests5.csv and the third check)"""
RE={
 147759011:('Published','Posted by Didh on the Planet Hunters TESS forum on December 14, 2026. Passes every test here.'),
 99435196:('Published','Posted by Kim on Zenodo first (Section 7). Passes every test here.'),
 468905918:('Published','The TESS Ten Thousand list of Kostov et al. (2025) calls it an eclipsing binary (Section 7). Passes every test here.'),
 470889000:('Published','On the list of transit candidates from Gaia DR4 (Section 7). Passes every test here.'),
 335494276:('Open','Two similar stars fit the dips and the Gaia spectra slightly better than one.'),
 158560037:('Rejected','Grazing, with a best-fit radius of 2.7 Jupiter radii, uncertain by 22%. Two similar stars fit slightly better than one.'),
 191549686:('Open','Its size is uncertain by 18%, just above our limit.'),
 416457649:('Open','Two similar stars fit slightly better than one. Its Gaia spectra are very noisy.'),
 95954910:('Open','Gaia DR4 sees a second star 0.35 arcseconds away and 3.5 magnitudes fainter, and it gives no RUWE for the main star. In DR3 the RUWE was 1.92, above our limit of 1.6. The margin against a hidden pair is 5.0.'),
}
OPEN='the cautious odds are below 70%'
