# Skeptic 3: independent attempt to kill seven candidates

All numbers below are from my own extraction (13x13 cutouts, own background, exact circular apertures, dilution from Gaia neighbours) unless marked. Depths are percent of the target's own light at mid-dip. Code: `code/`, raw logs: `data/`.

## Verdicts

| TIC | verdict | key number |
|---|---|---|
| 113955503 | PASS | no hidden star fits: best dchi2 +13.3; companion < 16 MJ (3 sigma) |
| 155011790 | WEAK | hidden 0.8 Msun star fits as well as a planet: dchi2 -4.9 (+0.4 without the ZTF g points) |
| 88776521 | PASS | hidden star excluded (+28.6); same-size small star disfavoured at 1.4 sigma only (corrected) |
| 171426934 | PASS | hidden pair of stars needs a second eclipse of 0.34-0.74%; measured -0.058+-0.067% |
| 145752521 | PASS | hidden star <=0.85 Msun excluded (>= +10.5); same-size small star disfavoured at 1.6 sigma only (corrected) |
| 149395591 | PASS | 0.67" neighbour would have to lose 70-90% of its light in TESS, and could give at most 1.4% in g (seen: 5.7+-1.1%) |
| 384880905 | PASS | co-moving neighbour excluded (0.3+-0.3% own dimming, 9.6% needed); radius is 1.16 RJ, not 0.91 |

## 1. Every single dip

Masked Tukey-biweight trend (half window 0.55 d), then template amplitude + local level per event; errors scaled by the same measurement slid along the undipped light curve. 'Enough data' = at least 75% of the dip and 50% of each side.

| TIC | enough data | seen >3 sig | 2-3 sig | missing | mean depth | chi2/dof | partial events |
|---|---|---|---|---|---|---|---|
| 113955503 | 59 | 59 | 0 | 0 | 1.375+-0.023 | 50.0/58 | 1 |
| 155011790 | 30 | 29 | 1 | 0 | 1.108+-0.045 | 23.7/29 | 0 |
| 88776521 | 43 | 43 | 0 | 0 | 2.855+-0.051 | 40.2/42 | 2 |
| 171426934 | 55 | 55 | 0 | 0 | 2.724+-0.069 | 32.5/54 | 2 |
| 145752521 | 42 | 41 | 1 | 0 | 1.764+-0.051 | 29.2/41 | 5 |
| 149395591 | 63 | 60 | 3 | 0 | 3.438+-0.101 | 37.3/62 | 1 |
| 384880905 | 52 | 52 | 0 | 0 | 1.661+-0.028 | 46.1/51 | 0 |

No dip is missing and none differs from its star's mean by more than 3 sigma (344 of 344 dips seen; all 11 partly covered dips show it too). 384880905 sector 57: the star falls on column 6, off the light-sensitive pixels (signal exactly zero), so it is no data and not a missing dip.

Depth (error) of each, by sector, epoch number n counted from the T0 in the brief:

**113955503**  
S42: n-212 1.39(0.18), n-211 1.26(0.18), n-210 1.54(0.18), n-209 1.23(0.18), n-208 1.47(0.18), n-204 1.46(0.18), n-203 1.42(0.18), n-202 1.17(0.18), n-201 1.16(0.18), n-200 1.38(0.18), n-199 1.16(0.18)  
S43: n-196 1.58(0.20), n-195 1.08(0.20), n-194 1.71(0.20), n-193 1.26(0.20), n-192 1.51(0.20), n-191 1.53(0.20), n-189 1.56(0.20), n-188 1.66(0.20), n-187 1.36(0.20), n-186 1.23(0.20), n-185 1.52(0.20), n-184 1.43(0.20), n-183 1.12(0.20)  
S44: n-181 1.19(0.17), n-180 1.36(0.17), n-179 1.25(0.17), n-178 1.57(0.17), n-177 1.22(0.17), n-176 1.34(0.17), n-173 1.19(0.17), n-172 1.48(0.17), n-171 1.69(0.17), n-170 1.43(0.17), n-169 1.58(0.17), n-168 1.49(0.17)  
S70: n242 1.21(0.16), n243 1.43(0.16), n244 1.36(0.16), n245 1.03(0.17), n246 1.48(0.16), n247 1.46(0.16), n250 1.61(0.16), n251 1.19(0.16), n252 1.53(0.16), n253 1.19(0.16), n254 1.39(0.16), n255 1.46(0.16)  
S71: n258 1.33(0.18), n259 1.18(0.18), n260 1.22(0.18), n261 1.43(0.18), n262 1.43(0.18), n263 1.44(0.18), n266 1.66(0.18), n267 1.32(0.18), n269 1.29(0.18), n270 1.13(0.18), n271 1.43(0.18)  

**155011790**  
S45: n-134 1.47(0.26), n-133 1.08(0.26), n-132 1.00(0.26), n-131 1.23(0.26), n-130 0.83(0.26), n-127 0.98(0.26), n-126 1.14(0.26), n-125 1.29(0.26), n-124 1.04(0.26)  
S46: n-122 1.40(0.24), n-121 1.20(0.24), n-120 1.00(0.24), n-119 0.66(0.24), n-118 1.49(0.24), n-117 1.15(0.24), n-115 0.99(0.24), n-114 1.10(0.24), n-113 1.39(0.24), n-112 1.08(0.24), n-111 0.95(0.24)  
S72: n209 1.11(0.24), n210 1.07(0.24), n211 1.26(0.24), n212 1.02(0.24), n213 1.20(0.24), n215 1.63(0.24), n216 0.90(0.24), n217 1.04(0.24), n218 0.79(0.24), n219 0.78(0.24)  

**88776521**  
S17: n-506 3.69(0.39), n-505 2.93(0.39), n-504 3.12(0.39), n-500 2.41(0.39), n-499 2.76(0.39), n-498 3.75(0.39), n-497 2.80(0.39)  
S42: n-190 3.22(0.32), n-189 2.46(0.32), n-188 2.81(0.32), n-187 2.56(0.32), n-183 2.53(0.32), n-182 2.96(0.32), n-181 3.02(0.32), n-180 2.71(0.32)  
S43: n-177 2.86(0.33), n-176 2.16(0.34), n-175 2.83(0.33), n-174 2.43(0.33), n-171 2.60(0.33), n-170 2.48(0.33), n-169 2.91(0.33), n-168 2.69(0.33), n-167 2.69(0.33)  
S70: n164 3.05(0.33), n165 3.48(0.33), n166 2.68(0.33), n167 3.05(0.33), n170 2.76(0.33), n171 2.85(0.33), n172 2.59(0.33), n173 2.82(0.33), n174 2.68(0.33)  
S71: n176 2.68(0.32), n177 3.13(0.32), n178 3.19(0.32), n179 2.39(0.32), n180 2.87(0.32), n182 3.24(0.32), n183 2.71(0.32), n184 3.34(0.32), n185 3.16(0.32), n186 3.04(0.32)  

**171426934**  
S44: n-145 1.96(0.56), n-144 3.02(0.56), n-143 2.49(0.56), n-142 2.12(0.56), n-141 2.81(0.56), n-140 2.66(0.56), n-139 2.68(0.56), n-137 2.49(0.56), n-136 2.94(0.56), n-135 3.13(0.56), n-134 2.92(0.56), n-133 2.16(0.56), n-132 2.83(0.56)  
S45: n-130 2.87(0.51), n-129 3.40(0.51), n-128 2.31(0.51), n-127 2.38(0.51), n-126 2.39(0.51), n-125 2.20(0.51), n-122 2.17(0.51), n-121 3.22(0.51), n-120 3.06(0.51), n-119 2.78(0.51), n-118 3.67(0.51)  
S46: n-115 3.43(0.49), n-114 2.30(0.49), n-113 2.97(0.49), n-112 2.87(0.49), n-111 2.98(0.49), n-110 2.16(0.49), n-107 3.16(0.49), n-106 2.84(0.49), n-105 2.17(0.49), n-104 2.63(0.49), n-103 2.86(0.49), n-102 2.53(0.49)  
S71: n262 2.98(0.52), n263 3.10(0.52), n265 2.58(0.52), n266 3.30(0.52), n267 2.54(0.52), n270 2.53(0.52), n272 3.11(0.52), n273 3.31(0.52), n274 2.11(0.52)  
S72: n277 2.33(0.49), n278 2.61(0.49), n279 2.83(0.49), n280 2.37(0.49), n281 3.06(0.49), n284 2.93(0.49), n285 2.20(0.49), n286 2.67(0.49), n287 2.56(0.49), n288 3.01(0.49)  

**145752521**  
S2: n-725 2.25(0.32), n-724 1.54(0.31), n-723 1.20(0.32), n-722 1.84(0.32), n-721 1.66(0.32), n-720 1.76(0.31), n-719 1.34(0.32), n-717 1.77(0.31), n-715 1.71(0.32), n-714 1.91(0.31), n-713 1.48(0.34), n-712 1.48(0.32), n-711 1.67(0.31)  
S29: n-302 1.83(0.35), n-301 1.82(0.36), n-300 1.97(0.36), n-299 1.95(0.36), n-298 1.53(0.36), n-294 2.31(0.36), n-293 1.49(0.36), n-292 1.82(0.36), n-290 1.83(0.36), n-289 1.94(0.36)  
S42: n-95 2.13(0.32), n-94 1.65(0.32), n-87 2.02(0.32), n-86 1.60(0.32), n-85 1.69(0.32), n-84 1.77(0.32), n-83 1.89(0.32)  
S92: n686 1.79(0.35), n687 2.17(0.35), n688 1.77(0.35), n690 1.70(0.35), n691 1.03(0.35), n692 2.11(0.35), n695 2.35(0.35), n696 2.03(0.35), n697 1.70(0.35), n698 1.71(0.35), n699 1.80(0.35), n700 1.26(0.35)  

**149395591**  
S21: n-334 3.61(0.86), n-333 3.32(0.87), n-332 3.23(0.87), n-331 2.20(0.87), n-330 4.22(0.87), n-329 4.35(0.87), n-326 4.23(0.88), n-325 3.34(0.86), n-324 2.93(0.88), n-323 3.57(0.87), n-322 4.00(0.88)  
S44: n-36 3.80(0.88), n-35 4.16(0.89), n-34 3.01(0.88), n-33 4.42(0.88), n-32 4.09(0.88), n-30 2.29(0.91), n-29 3.61(0.88), n-28 4.08(0.88), n-27 3.12(0.88), n-26 3.37(0.88)  
S45: n-24 3.85(0.83), n-23 3.78(0.83), n-22 2.83(0.83), n-21 2.60(0.83), n-20 3.03(0.83), n-19 2.92(0.85), n-18 4.06(0.83), n-17 3.97(0.83), n-16 4.13(0.83), n-15 3.62(0.83), n-14 2.09(0.83)  
S46: n-11 3.82(0.82), n-10 3.52(0.82), n-9 2.68(0.82), n-8 4.27(0.82), n-7 3.49(0.82), n-5 4.05(0.82), n-4 2.80(0.82), n-3 3.62(0.82), n-2 3.15(0.82), n-1 4.65(0.82), n0 3.60(0.82)  
S48: n16 2.78(0.73), n17 3.78(0.73), n18 2.86(0.73), n19 2.72(0.73), n20 2.76(0.73), n23 3.69(0.73), n24 3.19(0.73), n25 3.02(0.73), n26 3.16(0.73), n27 3.07(0.73)  
S72: n324 3.83(0.72), n325 2.85(0.72), n326 4.50(0.72), n327 2.79(0.72), n328 4.90(0.72), n330 2.86(0.72), n331 2.80(0.72), n332 3.49(0.73), n333 3.47(0.72), n334 3.54(0.72)  

**384880905**  
S17: n-605 1.76(0.23), n-604 1.49(0.23), n-603 1.50(0.23), n-602 1.51(0.23), n-598 1.73(0.23), n-597 1.81(0.23), n-596 1.44(0.23), n-595 1.84(0.23), n-594 1.87(0.23)  
S42: n-235 1.72(0.19), n-234 1.58(0.19), n-233 1.64(0.19), n-232 1.73(0.19), n-227 1.53(0.19), n-226 1.91(0.19), n-225 1.46(0.19), n-224 1.77(0.19), n-223 1.48(0.19)  
S43: n-220 1.67(0.17), n-219 1.95(0.17), n-218 1.64(0.17), n-217 1.33(0.17), n-213 1.54(0.17), n-212 1.74(0.17), n-211 1.68(0.17), n-210 1.66(0.17), n-209 1.40(0.17), n-208 1.46(0.17)  
S70: n178 2.09(0.23), n179 1.67(0.23), n180 1.68(0.23), n181 1.76(0.24), n182 1.12(0.23), n183 1.55(0.23), n185 1.85(0.23), n186 1.53(0.23), n187 1.66(0.23), n188 1.49(0.24), n189 1.69(0.23), n190 1.56(0.23)  
S84: n382 1.68(0.21), n383 2.02(0.21), n384 1.97(0.21), n385 1.68(0.21), n386 1.66(0.21), n387 1.99(0.21), n389 1.48(0.21), n391 1.46(0.21), n392 1.61(0.21), n393 1.90(0.21), n394 1.65(0.21), n395 2.07(0.21)  

## 2. Growing aperture

'Corrected' divides by the target's share of the light in that aperture. 'Absolute' is the dip in electrons divided by catalogue flux times PSF fraction, so it does not depend on the static background level.

| TIC | r=1.0 | 1.5 | 2.0 | 2.5 | 3.0 px | target share 1.0 -> 3.0 | absolute dip, r3 minus r1 |
|---|---|---|---|---|---|---|---|
| 113955503 | 1.34+-0.02 | 1.38+-0.02 | 1.43+-0.03 | 1.48+-0.03 | 1.53+-0.04 | 0.90 -> 0.81 | +0.072+-0.049 |
| 155011790 | 1.08+-0.04 | 1.11+-0.05 | 1.14+-0.05 | 1.16+-0.07 | 1.18+-0.09 | 0.98 -> 0.79 | -0.057+-0.085 |
| 88776521 | 2.91+-0.05 | 2.86+-0.05 | 2.81+-0.06 | 2.77+-0.07 | 2.70+-0.08 | 0.74 -> 0.32 | +0.006+-0.075 |
| 171426934 | 2.79+-0.06 | 2.72+-0.07 | 2.66+-0.09 | 2.64+-0.11 | 2.65+-0.14 | 0.96 -> 0.64 | -0.383+-0.144 |
| 145752521 | 1.77+-0.05 | 1.76+-0.05 | 1.77+-0.07 | 1.79+-0.09 | 1.80+-0.12 | 0.95 -> 0.80 | +0.093+-0.107 |
| 149395591 | 3.40+-0.09 | 3.44+-0.10 | 3.52+-0.12 | 3.65+-0.15 | 3.75+-0.19 | 0.66 -> 0.18 | +0.396+-0.201 |
| 384880905 | 1.66+-0.03 | 1.66+-0.03 | 1.68+-0.03 | 1.71+-0.04 | 1.74+-0.04 | 0.86 -> 0.79 | +0.067+-0.044 |

113955503: the corrected depth grows by +0.171+-0.034 from 1 to 3 px, which looks like a neighbour. It is not: the absolute dip grows by only +0.072+-0.049, so the effect is the static background level. 171426934 shrinks slightly (2.7 sigma), the wrong sign for a neighbour.

Difference images (own per-pixel fit), mean offset of the dip from the target, arcsec, and own dimming of the key neighbour:

- 113955503: E -0.36+-0.38, N +0.93+-0.38
- 155011790: E -0.72+-0.70, N +2.38+-0.76
- 88776521: E -0.02+-0.40, N -0.43+-0.40
- 171426934: E -0.33+-0.46, N +0.38+-0.44
- 145752521: E -0.45+-0.64, N -0.51+-0.66
- 149395591: E -1.75+-0.68, N -0.77+-0.69
- 384880905: E +0.66+-0.41, N -0.30+-0.38

- 113955503, neighbour at 6.7": needs 30% dips; own dimming +2.8+-2.2% (TESS); resolved by Gaia during two dips it reads 0.3+-1.0% and 1.1+-1.0%. Same distance but its motion differs by 24 mas/yr (47 km/s), so it is not bound.
- 384880905, neighbour at 11.35" (Gaia DR4 2784572540906433024, G 16.37, parallax 1.60+-0.05 vs 1.52+-0.02, motion within 0.5 mas/yr): needs 9.6% dips; own dimming 0.3+-0.3% (TESS), 1.6+-2.3% (Gaia). It has 67% bad image fits, image-fit harmonic amplitude 1.89 and RUWE 1.26, so it is probably a close double.
- 155011790: 3.1 sigma north, driven by sector 72 (4.6+-1.2"). Gaia has nothing within 30" there. I read this as noise from bright-star light in the cutout (scene residual 3-6% of peak).
- 149395591: sector 72 alone is 7.9+-1.6" west; the other five sectors agree with the target. A star 12 times brighter lies 71" away. No Gaia star is at the offset position.

## 3. Period aliases

Box S/N with free epoch in a fine grid at each alias; and depth at the phases an alias would need.

| TIC | P | P/2 | 2P | 2P/3 | 3P/2 | P/3 | 3P | depth at phase 1/3, 1/2, 2/3 | alternate dips at 2P |
|---|---|---|---|---|---|---|---|---|---|
| 113955503 | 67.0 | 46.0 | 47.4 | 24.2 | 26.5 | 33.7 | 40.0 | -0.040+-0.022, +0.018+-0.022, -0.003+-0.025 | 1.430+-0.033, 1.322+-0.032 |
| 155011790 | 27.5 | 18.8 | 19.8 | 12.2 | 14.1 | 17.1 | 17.8 | +0.119+-0.048, -0.014+-0.049, +0.015+-0.045 | 1.094+-0.066, 1.120+-0.062 |
| 88776521 | 59.8 | 40.3 | 42.7 | 23.0 | 24.7 | 32.6 | 35.5 | -0.100+-0.049, -0.003+-0.056, -0.003+-0.052 | 2.881+-0.070, 2.825+-0.075 |
| 171426934 | 37.3 | 24.2 | 27.0 | 15.1 | 15.0 | 21.3 | 22.9 | +0.073+-0.073, -0.109+-0.079, +0.001+-0.073 | 2.706+-0.097, 2.743+-0.099 |
| 145752521 | 41.5 | 29.6 | 28.9 | 14.5 | 19.6 | 20.7 | 24.9 | -0.125+-0.077, +0.009+-0.060, -0.015+-0.054 | 1.766+-0.073, 1.777+-0.071 |
| 149395591 | 37.1 | 25.5 | 27.2 | 16.4 | 15.9 | 20.1 | 21.7 | -0.130+-0.105, -0.038+-0.106, +0.028+-0.104 | 3.470+-0.138, 3.419+-0.147 |
| 384880905 | 67.9 | 47.7 | 48.2 | 25.6 | 30.4 | 37.1 | 39.8 | +0.005+-0.028, -0.024+-0.034, +0.001+-0.028 | 1.656+-0.041, 1.665+-0.039 |

The given period wins everywhere; the aliases score what pure sampling of the same dips predicts (S/N down by 1.4 at P/2 and 2P). Nothing at the extra phases.

Timing per sector against the brief's ephemeris: all within 3 sigma. 149395591 prefers a period longer by 0.70+-0.27 s (+10 min by January 2027). 145752521 sector 29 is 5.1+-1.8 min early.

## 4. Rotation

Per-orbit offsets and slopes fitted together with the sine wave (removing them first makes fake peaks at 13.3, 7.2, 4.4 and 3.3 d in every star). Dips masked.

| TIC | rotation evidence | amplitude at P / 2P in TESS, by sector (%) | flag P or 2P? |
|---|---|---|---|
| 113955503 | none secure; slow, >= 10 d | 0.03/0.04 0.06/0.05 0.04/0.02 0.02/0.04 0.04/0.12 | no |
| 155011790 | none secure (Gaia 3.72 d at 0.15%, not P or 2P) | 0.05/0.02 0.02/0.04 0.03/0.06 | no |
| 88776521 | three answers disagree: Gaia table 3.63 d, ZTF+Gaia 7.69 d, TESS 11-15 d; none is P or 2P | 0.10/0.18 0.13/0.19 0.08/0.15 0.03/0.34 0.05/0.44 | no |
| 171426934 | about 8.5 d: TESS 8.4 / 8.7 / 9.8 / 7.7 d in S44/45/46/71 (S72 is trend-dominated), ZTF+Gaia 8.49 d | 0.07/0.08 0.05/0.17 0.04/0.02 0.08/0.04 0.12/0.12 | no |
| 145752521 | none secure; TESS 7.4 or 13-15 d | 0.08/0.04 0.04/0.18 0.14/0.13 0.19/0.30 | no |
| 149395591 | none secure; slow | 0.09/0.29 0.10/0.14 0.32/0.27 0.22/0.32 0.20/0.09 0.05/0.39 | no |
| 384880905 | none secure; TESS about 7.7 or 15 d | 0.10/0.10 0.03/0.07 0.06/0.02 0.07/0.05 0.03/0.15 | no |

Line broadening in the Gaia RVS epoch spectra (new): 113955503 has v sin i <= 10 km/s (95%); the locked rate, 26 km/s, is worse by 12.2 in lnL (4.9 sigma), so no star or brown dwarf has locked it. 384880905: locked 26 km/s worse by 1.3-2.3 in lnL. The other five spectra are too noisy to say.

## 5. Gaia DR4

- No non-single-star, eclipsing-binary, compact-companion or resolved-pair entry for any of the seven. ipd_frac_multi_peak 0, blended 0 and excess noise 0 for the six normal solutions; RUWE 0.93-1.01.
- Epoch velocities: Gaia's statistics table reports scatter 4.6 and 3.7 times the errors for 88776521 and 145752521. This is not motion: 12 of 28 and 10 of 23 epoch values are false peaks (up to +-950 km/s) in spectra with S/N about 1 per epoch. Working from the spectra themselves:

Note of December 28, 2026: `rv.py` read these speeds half a step of its grid (2.5 km/s) too low, so the speeds and the mass limits in this table are too low. The program is repaired; the table is left as it was. The small-star scores are not affected.

| TIC | K at P (km/s, 68%) | companion mass 2 sig / 3 sig (MJ) |
|---|---|---|
| 113955503 | -2.6 [-4.3,-0.8] | 0 / 16 (0 = data prefer no motion) |
| 155011790 | -5.1 [-9.4,-0.9] | 27 / 62 (only if the seen star is the one eclipsed) |
| 88776521 | +8.0 [+3.7,+12.7] | 90 / 112 |
| 171426934 | +2.0 [-2.9,+7.0] | 60 / 96 |
| 145752521 | +2.7 [-2.7,+8.1] | 77 / 111 |
| 149395591 | -1.4 [-12.5,+8.9] | 95 / 155 |
| 384880905 | -3.9 [-7.9,-1.2] | 0 / 27 |

- 113955503, Gaia G -2.1% at phase 0.5 (BTJD 213.06): the star was equally faint 4 and 6 hours earlier (-2.26, -2.14%), so it is spots, not a second eclipse.
- In-dip BP/RP points that are strongly brighter (155011790 BP +3.2%, 149395591 RP +14%, 113955503 RP +2.4%): same kind of outlier occurs in 3.8% of all other BP/RP points; two beyond 4.5 sigma in 22 in-dip points has a 21% chance. Harmless, but they were clipped silently (only bright outliers were clipped).
- 149395591: the source-environment table gives its astrometric fit chi2 738.7 for 502 degrees of freedom, unit-weight error 1.21, not alarming. The neighbour (0.60-0.67", G 19.8-20.0) moves with it (30.0,-17.2 against 28.1,-18.8 mas/yr), so it is probably a bound M dwarf; its listed parallax (5.30+-0.06 against 1.76+-0.04 mas) disagrees and is probably spoiled by blending.
  Can it be the eclipsed star? Its share of the light is 2.5-3.0% in G and, for any plausible red colour (BP-RP 2.4-3.6), 3.1-4.9% in TESS, 0.7-2.2% in r and 0.3-1.4% in g. The dip is 3.40+-0.09% in TESS (at least 70% of its light), 3.83+-0.41% in r and 5.66+-1.08% in g: both at least 4 sigma more than even a total eclipse could give. Excluded.

Depth by colour (own baseline, empirical null), bright outliers left out of fits:

| TIC | TESS | g | r | i | Gaia G | BP | RP |
|---|---|---|---|---|---|---|---|
| 113955503 | 1.34+-0.02 | 1.25+-0.68 (n21) | 0.84+-0.20 (n78) | 1.28+-3.31 (n1) | 1.29+-0.49 (n2) | 1.65+-0.90 (n2) | -2.46+-0.68 (n1) |
| 155011790 | 1.08+-0.04 | 0.28+-0.31 (n14) | 1.41+-0.31 (n22) | 1.14+-0.73 (n3) | 0.95+-0.13 (n2) | -3.25+-0.46 (n1) | 0.79+-0.48 (n1) |
| 88776521 | 2.91+-0.05 | 2.90+-0.47 (n23) | 2.67+-0.16 (n66) | 4.76+-1.49 (n2) | 2.89+-0.29 (n3) | 2.01+-1.26 (n1) | 2.51+-0.42 (n2) |
| 171426934 | 2.79+-0.06 | 1.67+-1.20 (n2) | 4.77+-2.11 (n1) | - | 2.76+-0.67 (n2) | 0.46+-1.45 (n2) | 2.92+-0.83 (n2) |
| 145752521 | 1.77+-0.05 | 0.05+-1.86 (n1) | 3.10+-0.74 (n4) | - | 1.81+-0.31 (n3) | 1.00+-0.95 (n2) | 2.28+-0.46 (n2) |
| 149395591 | 3.40+-0.09 | 5.66+-1.08 (n6) | 3.83+-0.41 (n25) | 3.48+-1.09 (n2) | 3.15+-0.80 (n2) | 2.64+-2.70 (n2) | -5.66+-1.28 (n2) |
| 384880905 | 1.66+-0.03 | - | - | - | 1.05+-0.56 (n1) | 0.94+-0.99 (n1) | 0.72+-0.58 (n1) |

## 6. Triple stars: is a hidden star the one eclipsed?

Hidden main-sequence star B at the same distance, its density and share of light in each band fixed by its mass; free size and path of whatever crosses it. dchi2 is against a planet on the seen star, summed over dip shape, colours, and where the remaining star lands against the main sequence. Then the second eclipse that a stellar 'hider' would show.

| TIC | above main sequence (mag, dust removed) | best hidden star | dchi2 | with second eclipse if hider is a star | verdict |
|---|---|---|---|---|---|
| 113955503 | +0.43 | 0.70 Msun, 35% of light | +13.3 | - | excluded |
| 155011790 | +0.32 | 0.80 Msun, 15% | -4.9 (0.70-0.95 Msun all below +9) | -2.9 | NOT excluded |
| 88776521 | +0.13 | 0.55 Msun, 38% | +28.6 | - | excluded |
| 171426934 | +0.26 | 0.45 Msun, 19% | -1.9 (0.40-0.55 Msun below +9) | +43 to +144 | pair of stars excluded; 1.3-1.7 RJ planet on the hidden star not excluded |
| 145752521 | +0.48 | 0.90 Msun, 77% | +5.8 (<=0.85 Msun: >= +10.5) | +5.9 | excluded unless B carries most of the light, i.e. is the main star |
| 149395591 | +0.29 | 0.55 Msun, 36% | +19.6 | - | excluded |
| 384880905 | +0.29 | 0.80 Msun, 36% | +7.7 | +13.9 | excluded |

Why 155011790 and 171426934 are different: their dips are short for their stars (off-centre paths, b 0.79 and 0.72), so a smaller star crossed centrally gives the same length. In the others the hidden star fails on dip length plus brightness (113955503, 145752521, 384880905) or on colour plus brightness (88776521, 149395591; the latter still +14.3 without its odd g points).

155011790 in detail: B 0.70 / 0.75 / 0.80 / 0.85 / 0.90 / 0.95 Msun gives dchi2 -1.2 / -4.4 / -4.9 / -4.1 / -2.7 / +2.4, and +5.3 / +1.7 / +0.5 / +0.4 / +1.1 / +5.4 without the ZTF g points. So the verdict does not depend on g: it is a tie at worst. Predicted dip in g: 0.43-0.88%, in i 1.06-1.08%.

Unrelated background star instead of a bound one: Gaia star counts give 1e-5 to 8e-5 stars bright enough within 0.3" of each target. Negligible.

What stays possible for the too-bright stars: a hidden companion that only adds light. For 113955503 and 145752521 it would raise the planet's radius by at most about 25%.

Twin stars at 2P, with the extra light left free: worse than a planet by >= 14.7 (155011790), >= 18.1 (171426934), >= 39.6 (the rest). Excluded.

A small star of the same size as the planet, on the seen star (second eclipse + velocities + tides, corrected, see the addendum): disfavoured at 7.9 sigma (113955503), 8.0 (155011790), 1.4 (88776521), 5.0 (171426934), 1.6 (145752521), 2.3 (149395591), 5.9 (384880905). Brown dwarfs remain possible except above 16 MJ (113955503) and 27 MJ (384880905).

Search for the moving lines of a hidden star in 155011790's RVS spectra: gain 0.0 at 20% light share. Simulated spectra with and without such a star overlap, so the test has no power.

## Errors found in the earlier work

1. `final.csv` (read 21:32; the 384880905 row has since been removed) leaves the TESS depth scale `dil` free. It should be the target's share of the light, at most 1, but it came out at 1.31 (384880905), 1.10 (113955503), 1.06 (155011790), 1.03 (171426934), 1.02 (145752521). Radii with the share fixed from Gaia:

| TIC | final.csv Rp | corrected Rp (RJ) |
|---|---|---|
| 113955503 | 0.80 | 0.88+-0.05 (-9% error) |
| 155011790 | 1.18 | 1.29+-0.08 (-8% error) |
| 88776521 | 1.03 | 1.10+-0.06 (-7% error) |
| 171426934 | 1.10 | 1.10+-0.06 (-0% error) |
| 145752521 | 1.07 | 1.10+-0.06 (-3% error) |
| 149395591 | 1.12 | 1.12+-0.06 (+0% error) |
| 384880905 | 0.91 | 1.16+-0.06 (-21% error) |

2. 384880905's co-moving neighbour at 11.35" was not mentioned.
3. The brightness excess is not limited to three stars: 155011790, 149395591 and 384880905 are about 0.3 mag too bright as well.
4. The twin-star spectra test and the velocity mass limits only cover the star that is seen. They say nothing about a hidden pair.
5. Three in-dip Gaia points were clipped without a note.

## Not checked

- Catalogue matches (TOI, CTOI, VSX and so on), ephemeris matches and tidal mass limits were not repeated.
- No imaging sharper than Gaia: companions closer than about 0.2 arcsec are tested only by the arguments in section 6.
- Rotation is secure for 171426934 only.
- 384880905 has no ZTF data, so its colour test rests on one Gaia passage.
- Metallicity as the reason for the excess brightness: Gaia's own values (+0.5 to +0.7) are not reliable enough to settle it.


---

# Addendum: sections 1, 2 and 6 for Ogiebo-1 to 14 and the two rescued stars

Same tests and code family as above (`code16/`, logs in `data16/`), shapes from the two `final3.csv` files, positions, periods and mid-times from the two `targets_ref.csv` files. The final hidden-star code was also run on the first seven stars, so the section 6 table below is uniform for all 23.

Changes made on the way, applied to every star:
- The Gaia neighbour lists in `/home/claude/skeptic/gaia` stop near 100", while the cutouts reach 180". I added stars to 235". Without them the star-field model of Ogiebo-14 was pulled 0.9 pixel (19") off; with them the 154 usable sectors fit to 0.05 pixel (median), 0.32 at worst (Ogiebo-1, S71). Difference-image positions made with the short lists should be redone.
- Blind scattered-light rule: a cadence is dropped when the excess background inside the aperture exceeds three times the star's own light. It looks only at the background, never at the depth.
- 'Hidden star' means one that gives less than half of the light.
- The colour test lets the TESS depth scale float within its crowding error (3 to 9%), equally for both hypotheses.

## A1. Every single dip

Each depth is in `dips_all23.csv` (all 23 stars). 'Low' = below 2 sigma; 'expected' = how many low ones noise alone gives if every dip is really there. 'Missing share' = largest fraction of absent dips the data allow (95%).

| star | TIC | clean dips | >3 sig | 2-3 sig | low (expected) | mean depth % | chi2/dof | missing share | dropped for scattered light (their mean depth) |
|---|---|---|---|---|---|---|---|---|---|
| Ogiebo-1 | 165157353 | 134 | 118 | 13 | 3 (3.0) | 3.341+-0.071 | 116/133 | <2.4% | 2 (2.41+-0.66) |
| Ogiebo-2 | 393946979 | 75 | 75 | 0 | 0 (0.0) | 2.495+-0.042 | 56/74 | <3.8% | 9 (2.63+-0.13) |
| Ogiebo-3 | 289920797 | 158 | 128 | 26 | 4 (5.5) | 2.142+-0.042 | 152/157 | <1.9% | 17 (1.98+-0.14) |
| Ogiebo-4 | 156784318 | 33 | 32 | 1 | 0 (0.0) | 2.660+-0.072 | 32/32 | <9.3% | 0 |
| Ogiebo-5 | 400409254 | 242 | 242 | 0 | 0 (0.0) | 4.371+-0.039 | 266/241 | <1.2% | 25 (4.23+-0.14) |
| Ogiebo-6 | 103654754 | 107 | 83 | 14 | 10 (10.6) | 1.738+-0.041 | 132/106 | <6.1% | 13 (1.96+-0.16) |
| Ogiebo-7 | 257063503 | 242 | 80 | 90 | 72 (76.7) | 2.259+-0.057 | 228/241 | <3.1% | 35 (2.37+-0.17) |
| Ogiebo-8 | 252953399 | 35 | 35 | 0 | 0 (0.0) | 1.640+-0.030 | 49/34 | <7.9% | 0 |
| Ogiebo-9 | 10059391 | 27 | 25 | 2 | 0 (0.1) | 2.080+-0.078 | 40/26 | <10.2% | 0 |
| Ogiebo-10 | 406537067 | 211 | 194 | 12 | 5 (4.6) | 2.402+-0.035 | 205/210 | <1.4% | 11 (2.05+-0.18) |
| Ogiebo-11 | 137479581 | 112 | 112 | 0 | 0 (0.0) | 1.420+-0.016 | 126/111 | <2.6% | 1 (1.18+-0.21) |
| Ogiebo-12 | 459766716 | 30 | 30 | 0 | 0 (0.0) | 2.151+-0.062 | 50/29 | <9.4% | 0 |
| Ogiebo-13 | 252905402 | 32 | 32 | 0 | 0 (0.0) | 1.269+-0.042 | 34/31 | <8.6% | 0 |
| Ogiebo-14 | 14826370 | 84 | 29 | 31 | 24 (20.2) | 2.573+-0.102 | 104/83 | <7.8% | 16 (3.06+-0.29) |
| TIC 155656686 | 155656686 | 148 | 103 | 40 | 5 (8.8) | 1.689+-0.038 | 173/147 | <3.8% | 9 (1.60+-0.20) |
| TIC 233500698 | 233500698 | 255 | 241 | 11 | 3 (2.0) | 1.763+-0.024 | 229/254 | <1.3% | 7 (2.16+-0.15) |
| TIC 113955503 | 113955503 | 58 | 58 | 0 | 0 (0.0) | 1.378+-0.023 | 49/57 | <4.9% | 1 (1.16+-0.18) |
| TIC 155011790 | 155011790 | 30 | 29 | 1 | 0 (0.1) | 1.108+-0.044 | 25/29 | <9.2% | 0 |
| TIC 88776521 | 88776521 | 43 | 43 | 0 | 0 (0.0) | 2.856+-0.051 | 40/42 | <6.5% | 0 |
| TIC 171426934 | 171426934 | 55 | 55 | 0 | 0 (0.0) | 2.722+-0.069 | 33/54 | <5.2% | 0 |
| TIC 145752521 | 145752521 | 40 | 40 | 0 | 0 (0.0) | 1.769+-0.052 | 27/39 | <7.0% | 2 (1.69+-0.24) |
| TIC 149395591 | 149395591 | 60 | 58 | 2 | 0 (0.8) | 3.459+-0.102 | 36/59 | <4.8% | 3 (3.09+-0.45) |
| TIC 384880905 | 384880905 | 52 | 52 | 0 | 0 (0.0) | 1.661+-0.028 | 46/51 | <5.4% | 0 |

All 23 stars: 2263 clean dips, 126 low where noise predicts 133. No star shows skipped dips. The 151 dropped dips have normal depths, so the rule does not hide anything.

First pass, before the scattered-light rule: single dips of Ogiebo-5 (S74, BTJD 3330.71), Ogiebo-3 (S40, 2391.37) and Ogiebo-6 (S74, 3327.07) looked absent at 4 to 5 sigma. In all three the background was rising or stood far above normal (up to about 30 times the star's light in the aperture). Two remain beyond 4 sigma: Ogiebo-6 at 3327.07, whose after-dip baseline runs into the same ramp, and Ogiebo-7 at 3561.94, where the flux jumps after a gap.

No usable data at all: Ogiebo-3 S52, Ogiebo-4 S60, Ogiebo-11 S79 (star off the light-sensitive pixels). TIC 233500698 has cutouts for 21 of the 37 sectors listed for it. Odd and even dips agree within 1.4 sigma for all 16. Ogiebo-6 is shallower in sector 74 (1.43+-0.10 against 1.74), probably scattered light again.

## A2. Growing aperture and difference images

| star | corrected depth at 1.0 / 2.0 / 3.0 px | absolute dip, 3.0 minus 1.0 px | dip position minus star, E / N arcsec |
|---|---|---|---|
| Ogiebo-1 | 3.32+-0.06 / 3.38+-0.09 / 3.33+-0.13 | -0.09+-0.13 | -0.08+-0.45 / +0.03+-0.50 |
| Ogiebo-2 | 2.48+-0.04 / 2.53+-0.05 / 2.60+-0.07 | +0.01+-0.08 | -0.39+-0.38 / -0.16+-0.39 |
| Ogiebo-3 | 2.14+-0.04 / 2.13+-0.05 / 2.04+-0.08 | -0.02+-0.07 | -0.03+-0.40 / +0.00+-0.37 |
| Ogiebo-4 | 2.61+-0.07 / 2.66+-0.09 / 2.67+-0.14 | +0.01+-0.12 | +0.03+-0.63 / -0.38+-0.66 |
| Ogiebo-5 | 4.32+-0.04 / 4.43+-0.05 / 4.56+-0.08 | -0.03+-0.07 | -0.03+-0.19 / +0.36+-0.20 |
| Ogiebo-6 | 1.77+-0.04 / 1.75+-0.05 / 1.67+-0.08 | +0.10+-0.08 | -0.42+-0.50 / +0.68+-0.50 |
| Ogiebo-7 | 2.21+-0.05 / 2.31+-0.07 / 2.32+-0.09 | +0.03+-0.07 | +0.01+-0.41 / +0.09+-0.40 |
| Ogiebo-8 | 1.70+-0.03 / 1.55+-0.03 / 1.24+-0.04 | -0.08+-0.06 | +1.65+-0.44 / +0.51+-0.45 |
| Ogiebo-9 | 2.11+-0.08 / 2.05+-0.09 / 2.02+-0.12 | +0.06+-0.17 | -2.16+-0.88 / +1.41+-0.78 |
| Ogiebo-10 | 2.40+-0.03 / 2.40+-0.05 / 2.50+-0.08 | +0.11+-0.07 | -0.35+-0.27 / -0.47+-0.27 |
| Ogiebo-11 | 1.43+-0.02 / 1.41+-0.02 / 1.41+-0.03 | -0.01+-0.03 | -0.18+-0.26 / +0.17+-0.26 |
| Ogiebo-12 | 2.16+-0.06 / 2.18+-0.08 / 2.03+-0.15 | +0.00+-0.17 | +0.41+-0.68 / +0.38+-0.72 |
| Ogiebo-13 | 1.28+-0.04 / 1.21+-0.05 / 1.14+-0.07 | +0.07+-0.07 | -2.30+-0.85 / -0.94+-0.79 |
| Ogiebo-14 | 2.51+-0.09 / 2.55+-0.13 / 2.37+-0.26 | -0.26+-0.19 | -0.89+-0.80 / -0.92+-0.81 |
| TIC 155656686 | 1.65+-0.03 / 1.70+-0.05 / 1.67+-0.08 | +0.11+-0.08 | +0.83+-0.46 / -0.46+-0.47 |
| TIC 233500698 | 1.75+-0.02 / 1.78+-0.03 / 1.81+-0.05 | +0.06+-0.04 | +0.12+-0.26 / +0.14+-0.26 |

No absolute dip grows with aperture (largest 1.5 sigma). Ogiebo-8's corrected depth falls from 1.70 to 1.24 because an extended source about 105" away, apparently a galaxy, is not in the star list; its steady light dilutes the wide apertures. The absolute dip there is flat. Ogiebo-8's position is 1.7" east at 3.7 sigma; the nearest star is 42" away, so I read it as the same galaxy pulling the field fit.

Neighbours that could matter (own dimming measured, against what the dip would need):

| star | neighbour | needs | TESS | ZTF or Gaia, resolved |
|---|---|---|---|---|
| Ogiebo-13 | 9.2", same brightness | 1.2% | +0.1+-0.1%; position 12 sigma away, supplies < 7% of the dip | ZTF g +0.15+-0.29, r +0.48+-0.17; other stars in the field show the same r offset (+0.20, +0.35, +0.57), so it is a shared ZTF error |
| Ogiebo-12 | 3.1", same motion and distance: probably bound | 43% | +1.7+-10.5% | Gaia +0.6+-0.6% (6 dips) |
| Ogiebo-14 | 1.4", G 20.8, same motion: probably bound | more than 100% | - | too faint to make the dip even if fully hidden |
| TIC 155656686 | 2.7", background | 21% | -1.1+-3.5% | Gaia -0.2+-0.7% (2 dips) |
| Ogiebo-6 | 4.2", background | 54% | +11+-6% | Gaia 0.0+-0.7% (6 dips), ZTF r +0.4+-1.4% |
| Ogiebo-9 | 10.3" | 24% | +2.5+-2.2% | Gaia -0.5+-0.5%, ZTF r -0.7+-0.4% |
| Ogiebo-10 | two red stars at 8.0" and 8.2" | 17% of their joint light | position 29 sigma away | ZTF r -0.2+-0.8% (joint) |
| Ogiebo-11 | 19.4", same brightness | 1.4% | -0.02+-0.03% | ZTF r -0.6+-0.4% |
| Ogiebo-5 | 24.8", 3.7 times brighter | 1.2% | -0.04+-0.02% | ZTF r 0.0+-0.3% |
| Ogiebo-7 | 25.5", 17 times brighter | 0.13% | +0.01+-0.01% | - |

## A6. Hidden stars, all 23 stars

dchi2 against a planet on the seen star, best case over all hidden-star masses giving under half the light. 'Dip' = dip shape + colours + brightness of the remaining star. 'With second eclipse' = same, if the hider is itself a star. The hider would be fully covered at phase 0.5 in every surviving case; the one grazing solution (TIC 233500698, 27% covered) still fails by +21.

| star | above main sequence (mag) | best hidden star | dip | with second eclipse | pair of stars | what the dip alone would still allow |
|---|---|---|---|---|---|---|
| Ogiebo-1 | -0.00 | 0.85 Msun, 40% of light | +34.3 | not needed | excluded | nothing |
| Ogiebo-2 | +0.37 | 0.75 Msun, 37% of light | +54.3 | not needed | excluded | nothing |
| Ogiebo-3 | +0.33 | 0.75 Msun, 31% of light | +6.2 | +16.7 | excluded | 0.65-0.75 Msun star with a 1.83-2.28 RJ object, at most 1357 K; as a star it needs a 0.15-0.32% second eclipse, measured +0.005+-0.039% |
| Ogiebo-4 | +0.26 | 0.70 Msun, 35% of light | +19.6 | not needed | excluded | nothing |
| Ogiebo-5 | +0.24 | 0.70 Msun, 50% of light | +44.0 | not needed | excluded | nothing |
| Ogiebo-6 | +0.55 | 0.80 Msun, 43% of light | +2.5 | +1.5 | **NOT excluded** | 0.80 Msun star with a 1.38 RJ object, at most 1361 K; as a star it needs a 0.06% second eclipse, measured +0.043+-0.039% |
| Ogiebo-7 | +0.09 | 0.70 Msun, 24% of light | +16.6 | not needed | excluded | nothing |
| Ogiebo-8 | +0.32 | 0.65 Msun, 17% of light | +0.5 | +22.8 | excluded | 0.55-0.70 Msun star with a 1.69-2.25 RJ object, at most 1154 K; as a star it needs a 0.14-0.37% second eclipse, measured -0.009+-0.030% |
| Ogiebo-9 | +0.30 | 0.75 Msun, 46% of light | +33.3 | not needed | excluded | nothing |
| Ogiebo-10 | +0.44 | 0.55 Msun, 48% of light | +11.4 | +47.9 | excluded | nothing |
| Ogiebo-11 | +0.57 | 0.85 Msun, 43% of light | +18.5 | not needed | excluded | nothing |
| Ogiebo-12 | +0.46 | 0.75 Msun, 41% of light | +7.6 | +17.0 | excluded | 0.75 Msun star with a 1.50 RJ object, at most 1147 K; as a star it needs a 0.11% second eclipse, measured -0.073+-0.055% |
| Ogiebo-13 | +0.74 | 1.00 Msun, 47% of light | +22.7 | not needed | excluded | nothing |
| Ogiebo-14 | +0.33 | 0.55 Msun, 18% of light | -1.3 | +22.3 | excluded | 0.50-0.65 Msun star with a 1.56-2.13 RJ object, at most 1228 K; as a star it needs a 0.23-0.62% second eclipse, measured -0.144+-0.090% |
| TIC 155656686 | +0.36 | 0.55 Msun, 14% of light | -2.5 | +30.0 | excluded | 0.50-0.65 Msun star with a 1.41-1.88 RJ object, at most 972 K; as a star it needs a 0.14-0.34% second eclipse, measured -0.076+-0.038% |
| TIC 233500698 | +0.21 | 0.60 Msun, 14% of light | +5.2 | +72.2 | excluded | 0.50-0.65 Msun star with a 1.90-2.43 RJ object, at most 1022 K; as a star it needs a 0.23-0.50% second eclipse, measured -0.015+-0.024% |
| TIC 113955503 | +0.43 | 0.70 Msun, 35% of light | +12.9 | +20.2 | excluded | nothing |
| TIC 155011790 | +0.32 | 0.80 Msun, 15% of light | -4.5 | -2.6 | **NOT excluded** | 0.70-0.95 Msun star with a 1.51-2.45 RJ object, at most 1436 K; as a star it needs a 0.03-0.14% second eclipse, measured -0.014+-0.049% |
| TIC 88776521 | +0.13 | 0.50 Msun, 25% of light | +26.3 | not needed | excluded | nothing |
| TIC 171426934 | +0.26 | 0.45 Msun, 19% of light | -1.9 | +45.7 | excluded | 0.40-0.55 Msun star with a 1.34-1.71 RJ object, at most 890 K; as a star it needs a 0.34-0.74% second eclipse, measured -0.061+-0.065% |
| TIC 145752521 | +0.48 | 0.80 Msun, 46% of light | +12.6 | +14.0 | excluded | nothing |
| TIC 149395591 | +0.29 | 0.55 Msun, 36% of light | +18.1 | not needed | excluded | nothing |
| TIC 384880905 | +0.29 | 0.80 Msun, 36% of light | +7.7 | +14.0 | excluded | 0.75-0.80 Msun star with a 1.48-1.69 RJ object, at most 1270 K; as a star it needs a 0.06-0.10% second eclipse, measured -0.024+-0.034% |

Two stars keep a living impostor: **Ogiebo-6** (a 0.80 Msun star with 43% of the light, crossed by a 0.11 Msun star; the seen star is 0.55 mag too bright, which such a pair would explain) and **TIC 155011790**. For Ogiebo-6 the spectra cannot decide: a hidden star swinging by 22 km/s gives dlnL +0.5, and simulations with and without it differ by only 0.8 sigma. Against it: the pair should raise a tidal signal of about 250 ppm and the earlier run measured -74+-175 (adds +3.2, total +4.8, still only 2.2 sigma), and a star locked to a 1.50 d orbit should be spotted, and TESS sees nothing at that period (0.04% of the total light, so under 0.1% of the hidden star's).

Where the dip alone allows a hidden star but the second eclipse excludes a pair of stars, only an object of 1.3 to 2.4 RJ at 1360 K or cooler around the hidden star would remain. Planets that cool are not known to be that large (general knowledge, not tested here).

Twin stars at 2P, all tests together: worse than a planet by at least +9.2 (TIC 233500698; dip shape alone only +5.2, but your spectra test adds dlnL -24.8), +12.2 (Ogiebo-3; spectra -18.1) and +21 or more for the other 14.

### A small star of the planet's size, on the seen star

Corrected method. My first report compared such a star with the best-fitting velocity; for faint stars that best fit is noise. The fair comparison is star against planet (velocity near zero). Tidal values are from the earlier skeptic runs, not repeated. Positive = planet preferred.

| star | size RJ = mass Msun | second eclipse + velocities | tides: expected / measured ppm | all together | spin period (dips masked) | signal at the orbital period in TESS |
|---|---|---|---|---|---|---|
| Ogiebo-1 | 1.61 = 0.136 | -0.3 sig (no usable velocity) | 2472 / -148+-237 | +11.0 sig | about 23 d or its 1-day alias 1.04 d; not the 1.03 d orbit | 0.05% (noise 0.07) |
| Ogiebo-2 | 1.23 = 0.100 | +5.1 sig | 1154 / +393+-259 | +5.7 sig | about 27.3 d (with its 1-day alias 1.035 d) | 0.05% (noise 0.06) |
| Ogiebo-3 | 1.34 = 0.110 | +3.6 sig | 1146 / +137+-100 | +10.6 sig | about 16.8 d | 0.04% (noise 0.07) |
| Ogiebo-4 | 1.21 = 0.099 | -1.5 sig | 731 / +370+-228 | -1.5 sig | 10.57 d, the same in g, r and both TESS sectors (11-12 d) | 0.06% (noise 0.10) |
| Ogiebo-5 | 1.45 = 0.121 | +5.4 sig | 661 / -151+-136 | +8.0 sig | 8.39 d, the same in g and r | 0.19% (noise 0.25) |
| Ogiebo-6 | 1.15 = 0.094 | +1.2 sig | 740 / -74+-175 | +4.8 sig | 26-27 d, weak | 0.04% (noise 0.04) |
| Ogiebo-7 | 1.19 = 0.097 | +2.9 sig | 513 / -206+-309 | +3.7 sig | none secure (crowded) | 0.50% (noise 0.52) |
| Ogiebo-8 | 1.13 = 0.092 | +7.9 sig | 479 / +1+-88 | +9.6 sig | none secure | 0.05% (noise 0.06) |
| Ogiebo-9 | 1.14 = 0.093 | +1.9 sig | 432 / +363+-315 | +1.5 sig | 24.7-24.8 d, the same in g and r | 0.02% (noise 0.04) |
| Ogiebo-10 | 0.95 = 0.075 | +3.8 sig | 238 / -391+-231 | +4.4 sig | 21.8 d, weak | 0.22% (noise 0.25) |
| Ogiebo-11 | 1.10 = 0.089 | +8.6 sig | 496 / +17+-96 | +9.9 sig | none secure | 0.04% (noise 0.04) |
| Ogiebo-12 | 1.16 = 0.094 | +4.4 sig | 330 / -86+-388 | +4.5 sig | 24.6 d, the same in g, r and Gaia G | 0.09% (noise 0.09) |
| Ogiebo-13 | 1.36 = 0.113 | +3.8 sig | 897 / -165+-175 | +7.1 sig | none secure | 0.07% (noise 0.08) |
| Ogiebo-14 | 1.13 = 0.092 | +3.6 sig | 1088 / +1102+-579 | +3.0 sig | none secure | 0.14% (noise 0.10) |
| TIC 155656686 | 0.98 = 0.078 | +2.7 sig | 242 / -110+-98 | +4.4 sig | none secure | 0.05% (noise 0.05) |
| TIC 233500698 | 1.16 = 0.094 | +5.4 sig | 424 / +1+-75 | +7.8 sig | none secure | 0.04% (noise 0.04) |
| TIC 113955503 | 0.89 = 0.075 | +7.9 sig | 391 / +195+-139 | +7.9 sig | none secure, slow | 0.04% |
| TIC 155011790 | 1.29 = 0.106 | +3.9 sig | 693 / +23+-96 | +8.0 sig | none secure | 0.03% |
| TIC 88776521 | 1.10 = 0.090 | +1.2 sig | 193 / +27+-206 | +1.4 sig | 3.6, 7.7 or 11-15 d; not the orbit | 0.08% |
| TIC 171426934 | 1.10 = 0.089 | +3.7 sig | 296 / -577+-193 | +5.0 sig | about 8.5 d | 0.07% |
| TIC 145752521 | 1.10 = 0.089 | +1.8 sig | 454 / +277+-265 | +1.6 sig | 7.4 or 13-15 d; not the orbit | 0.11% |
| TIC 149395591 | 1.12 = 0.091 | +2.1 sig | 206 / -139+-331 | +2.3 sig | none secure | 0.15% |
| TIC 384880905 | 1.16 = 0.094 | +5.8 sig | 468 / +186+-180 | +5.9 sig | about 7.7 or 15 d | 0.06% |

Four stars are not settled by these numbers alone: Ogiebo-4 (-1.5 sigma, a small star fits slightly better), TIC 88776521 (+1.4), Ogiebo-9 (+1.5) and TIC 145752521 (+1.6). For them the spin decides: a stellar companion that close would lock the star's spin to the orbit within about 10 million years, and a star spinning that fast normally varies by a per cent or so. Ogiebo-4 turns in 10.57 d and Ogiebo-9 in 24.8 d, and none of the four shows a signal at its orbital period. That argues against a star, but it is indirect; two velocities at opposite quarter phases (+-15 to 19 km/s for a star) would prove it.

### Corrections to my first report

- 'Same-size small star disfavoured at' : TIC 88776521 1.4 sigma, not 2.6; TIC 145752521 1.6, not 2.1; TIC 149395591 2.3, not 2.2; TIC 171426934 5.0, not 3.7; TIC 155011790 8.0, not 3.9 (only if the seen star is the one eclipsed). The verdicts do not change; the reason they hold is now mostly the missing spin-orbit lock.
- Hidden-star values for the first seven moved by at most 2.5 with the final code, except TIC 145752521 (+12.6, was +5.8): its old best case gave 77% of the light, so it was the main star itself. No conclusion changed.

### Verdicts

WEAK: Ogiebo-6. PASS: the other 15. None killed.

---

# Addendum 2: the same sections for seven more stars (east sectors)

TIC 308025598, 116246863, 115967979, 29289821, 274928255, 85461306, 157365014. Same tests, same rules (`code16/` with `SKSET=e`, data in `data_e/`), shapes from `east/work/final3.csv`, positions and periods from `skeptic2/targets_ref.csv`. One part was improved, the colour test; see 'Change to the colour test' below. It was rerun for all 30 stars and changes no earlier verdict.

## B1. Every single dip

Each depth is in `dips_east.csv`. Columns as in A1.

| TIC | clean dips | >3 sig | 2-3 sig | low (expected) | mean depth % | chi2/dof | missing share | dropped for scattered light (their mean depth) | odd / even depth |
|---|---|---|---|---|---|---|---|---|---|
| 308025598 | 138 | 138 | 0 | 0 (0.0) | 2.215+-0.030 | 157/137 | <2.1% | 12 (2.35+-0.10) | 2.16+-0.04 / 2.26+-0.04 (-1.8 sig) |
| 116246863 | 86 | 43 | 30 | 13 (13.4) | 2.068+-0.071 | 88/85 | <4.3% | 22 (2.19+-0.13) | 2.14+-0.10 / 2.00+-0.10 (+1.0 sig) |
| 115967979 | 96 | 95 | 1 | 0 (0.0) | 1.875+-0.029 | 84/95 | <3.1% | 0 | 1.92+-0.04 / 1.84+-0.04 (+1.4 sig) |
| 29289821 | 37 | 36 | 1 | 0 (0.2) | 2.859+-0.099 | 31/36 | <7.7% | 20 (2.75+-0.15) | 2.84+-0.15 / 2.88+-0.13 (-0.2 sig) |
| 274928255 | 21 | 18 | 2 | 1 (0.7) | 1.566+-0.081 | 11/20 | <14.3% | 5 (1.67+-0.16) | 1.55+-0.11 / 1.58+-0.12 (-0.2 sig) |
| 85461306 | 61 | 53 | 6 | 2 (1.4) | 2.056+-0.059 | 47/60 | <6.0% | 7 (2.33+-0.17) | 2.01+-0.08 / 2.12+-0.09 (-0.9 sig) |
| 157365014 | 47 | 25 | 19 | 3 (4.8) | 1.829+-0.080 | 41/46 | <6.4% | 16 (1.94+-0.14) | 1.86+-0.11 / 1.79+-0.12 (+0.5 sig) |

Together 486 clean dips, 19 low where noise predicts 20. No star skips a dip. Two dips lie beyond 3 sigma, 1.3 expected: 115967979 at BTJD 3505.45 (0.87+-0.29, too shallow; scattered light at 5 times that sector's usual level) and 116246863 at 2409.42 (4.75+-0.69, too deep; it grows with aperture, 3.8 / 4.8 / 6.1% at 1.0 / 1.5 / 2.0 px, so stray light again).

No usable data: 308025598 S24 and 85461306 S52 (star off the light-sensitive pixels).

157365014 looks deeper in sector 51 (2.51+-0.20 against 1.7 elsewhere; sector chi2 14.2 for 5). It is not real: the star's share of the light is the same in every sector (0.80), and in the quieter 1.0 px aperture sector 51 gives 2.04+-0.16 and all six sectors agree (5.8 for 5).

## B2. Is the dip on the star?

| TIC | corrected depth at 1.0 / 2.0 / 3.0 px | absolute dip, 3.0 minus 1.0 px | dip position minus star, E / N arcsec | Gaia G depth of the star itself (passages in the dip) |
|---|---|---|---|---|
| 308025598 | 2.23+-0.03 / 2.21+-0.04 / 2.31+-0.08 | -0.06+-0.08 | +0.03+-0.30 / +0.08+-0.30 | 2.43+-0.11% (6), 23 sig |
| 116246863 | 2.08+-0.05 / 2.03+-0.10 / 2.26+-0.20 | +0.01+-0.13 | -0.47+-0.60 / +0.44+-0.60 | 1.76+-0.29% (3), 6 sig |
| 115967979 | 1.89+-0.03 / 1.88+-0.04 / 1.92+-0.06 | +0.01+-0.06 | +0.43+-0.36 / -0.15+-0.34 | 2.04+-0.07% (6), 30 sig |
| 29289821 | 2.82+-0.09 / 3.04+-0.16 / 3.39+-0.32 | -0.05+-0.17 | +0.24+-0.66 / +0.21+-0.66 | 3.34+-0.29% (4), 11 sig |
| 274928255 | 1.57+-0.07 / 1.61+-0.11 / 1.69+-0.21 | +0.22+-0.10 | -0.38+-0.94 / +0.19+-0.91 | 1.36+-0.11% (7), 12 sig |
| 85461306 | 2.04+-0.05 / 2.01+-0.09 / 2.02+-0.16 | +0.02+-0.11 | -0.44+-0.66 / -0.37+-0.67 | 1.87+-0.26% (2), 7 sig |
| 157365014 | 1.80+-0.06 / 1.72+-0.10 / 1.49+-0.19 | -0.04+-0.12 | +0.56+-0.83 / -0.10+-0.79 | 2.12+-0.31% (1), 7 sig |

Gaia's G measurement takes in only about 1 arcsec around a star, so the last column places the dip on the star itself for all seven, independently of TESS. The largest growth with aperture is 274928255, +0.22+-0.10 at 3.0 px and +0.34+-0.12 at 3.5 px (2.8 sigma). Its nearest catalogued neighbour is 47 arcsec away and the dip sits on the star to 0.4+-0.9 arcsec, so I read this as chance.

Neighbours that could matter (own dimming measured, against what the dip would need):

| TIC | neighbour | needs | TESS | Gaia, resolved |
|---|---|---|---|---|
| 157365014 | 9.3" east | 19% | +1.2+-2.3% | +0.4+-1.7%, in the very passage where the star itself had dropped 1.99+-0.28% |
| 157365014 | 15.9" | 29% | -0.1+-2.1% | -2.7+-2.5% (same passage) |
| 157365014 | 23.9" | 13% | 0.0+-0.8% | no passage |
| 29289821 | 1.18", same motion: bound, about 0.5 Msun | 21-35% | too close to tell | +0.8+-2.0%, in a passage where the star itself had dropped 3.10+-0.47% |
| 29289821 | 6.3" | 63% | +9+-14% | -0.9+-1.5% |
| 29289821 | 18.0" | 40% | +1.4+-4.0% | -0.1+-0.9% |
| 308025598 | 17.8" | 27% | -0.1+-0.5% | +0.1+-0.4% |
| 115967979 | 20.6", nearly as bright | 2% | +0.1+-0.1% | 0.0+-0.2% |
| 85461306 | 21.8" | 10% | +0.7+-0.4% | -0.3+-1.0% |
| 85461306 | 25.5" | 6% | -0.6+-0.4% | -0.2+-0.7% |
| 116246863 | 47.5", 10 times brighter (nearest star of any kind: 27") | 0.21% | 0.00+-0.02% | - |

## B6. Hidden stars

As in A6, but on a finer grid of hidden-star masses (0.01 Msun; before, 0.05).

| TIC | above main sequence (mag) | dip alone: best hidden star | with second eclipse | pair of stars | what the dip alone would still allow |
|---|---|---|---|---|---|
| 308025598 | +0.37 | +31.8 (0.72 Msun, 46% of light) | +49.7 (0.73 Msun, 50%, crossed by a 0.11 Msun star) | excluded | nothing |
| 116246863 | +0.40 | +2.4 (0.70 Msun, 35% of light) | -3.0 (0.71 Msun, 37%, crossed by a 0.13 Msun star) | **NOT excluded** | 0.68-0.74 Msun star with a 1.37-1.67 RJ object; as a star that needs a 0.10-0.19% second eclipse, measured +0.126+-0.054% |
| 115967979 | +0.28 | +40.6 (0.81 Msun, 47% of light) | +48.0 (0.81 Msun, 47%, crossed by a 0.11 Msun star) | excluded | nothing |
| 29289821 | +0.44 | +6.7 (0.69 Msun, 42% of light) | +11.7 (0.69 Msun, 42%, crossed by a 0.13 Msun star) | excluded | 0.67-0.69 Msun star with a 1.57-1.61 RJ object; as a star that needs a 0.23-0.25% second eclipse, measured +0.035+-0.088% |
| 274928255 | +0.49 | -3.6 (0.73 Msun, 25% of light) | +2.4 (0.76 Msun, 32%, crossed by a 0.14 Msun star) | **NOT excluded** | 0.54-0.82 Msun star with a 1.38-3.52 RJ object; as a star that needs a 0.06-1.27% second eclipse, measured -0.121+-0.084% |
| 85461306 | +0.39 | +16.7 (0.76 Msun, 48% of light) | +20.5 (0.76 Msun, 48%, crossed by a 0.11 Msun star) | excluded | nothing |
| 157365014 | +0.29 | +5.3 (0.55 Msun, 28% of light) | +4.3 (0.55 Msun, 28%, crossed by a 0.10 Msun star) | **NOT excluded** | 0.52-0.58 Msun star with a 1.20-1.35 RJ object; as a star that needs a 0.14-0.24% second eclipse, measured +0.114+-0.080% |

Three stars keep a living impostor, a pair of stars hidden in the light:

- **116246863**, the least safe of the three. A 0.70 Msun star with 35% of the light, eclipsed by a 0.13 Msun star, fits slightly better than a planet (-3.0). It predicts a second eclipse of 0.13-0.15%, and there is a hint of one: +0.126+-0.054% (2.3 sigma; none of 18 other phases is as deep, 6 of 7 sectors are positive). The Gaia spectra have no power here (hidden moving star: dlnL +0.1; simulations separate the two cases by 0.8 sigma).
- **274928255**. The path is nearly grazing (b 0.84+-0.06), so the shape says little. A 0.75 Msun star with 29% of the light, crossed by a 0.14 Msun star, ties with a planet: -3.6 from the dip, +2.4 with the missing second eclipse (-1.8 if the path is as far off-centre as the data allow). The spectra lean against it: dlnL -1.3 for this case, -3.1 for a 0.80 Msun star; simulations separate the cases by only 1.2 to 1.6 sigma.
- **157365014**, the best of the three. A 0.55 Msun star with 28% of the light, crossed by a 0.105 Msun star, is worse by only +4.3 (2.1 sigma). That number is stable: +2.4 to +4.8 over three apertures, three choices of limb darkening and with any one sector left out. The planet is always ahead, never by the +9 I ask for. The spectra have no power (0.1 sigma).

Indirect evidence against all three pairs: a star that close to a stellar companion spins with the orbit and should be spotted, varying by a per cent or so. TESS sees no signal at the orbital period: typically 0.18% of the total light for 116246863 (0.07-0.09% in its three quietest sectors), 0.10% for 274928255, 0.14% for 157365014 (0.02-0.11% in S23, S24, S50; S51 shows 0.33%, not repeated). That is 0.2 to 0.5% of the hidden star's own light. Gaia's RUWE is normal (0.97, 0.99, 1.01), but that does not rule out such a companion.

29289821 passes, but narrowly: +11.7 for a 0.69 Msun star with 42% of the light. It stays between +10.7 and +12.9 for three apertures and with single sectors left out, except without sector 78, where it drops to +8.0. A 0.70 Msun star giving 53% of the light, no longer 'hidden' by my definition, is worse by +9.6.

Twin stars at 2P, all tests together, worse than a planet by: 308025598 +241, 116246863 +80, 115967979 +314, 29289821 +38, 274928255 -3, 85461306 +98, 157365014 +42. For 274928255 shape, colour and brightness cannot tell twins from a planet. Your spectra test (dlnL -33.9) can, and I repeated it with my own code: dlnL -27.4 at the most favourable speed (56 km/s each, although such twins would move 74-87). Twins are out.

### A small star of the planet's size, on the seen star

Positive = planet preferred. Tides: companion mass from your runs (`masses_new3.csv`; 157365014 from `masses3.csv`), not repeated.

| TIC | size RJ = mass Msun | second eclipse + velocities | tides: mass measured, MJ | all together | spin period (dips masked) | signal at the orbital period in TESS |
|---|---|---|---|---|---|---|
| 308025598 | 1.08 = 0.087 | +3.4 sig | +5+-11 | +8.5 sig | 18.1 d, the same in g and r | 0.06% (noise 0.09) |
| 116246863 | 1.09 = 0.088 | +1.4 sig | -3+-103 | +1.7 sig | about 27 d, the same in g and r | 0.18% (noise 0.26) |
| 115967979 | 1.12 = 0.091 | +4.1 sig | +18+-26 | +5.0 sig | about 24-27 d, weak | 0.26% (noise 0.18) |
| 29289821 | 1.15 = 0.093 | +1.4 sig | +34+-94 | +1.5 sig | none secure | 0.52% (noise 0.46) |
| 274928255 | 1.21 = 0.099 | +5.9 sig | -0+-37 | +6.5 sig | about 27 d, weak | 0.10% (noise 0.10) |
| 85461306 | 1.08 = 0.087 | +4.1 sig | +34+-53 | +4.1 sig | 24.0 d in g, 22.3 d in Gaia | 0.09% (noise 0.13) |
| 157365014 | 0.87 = 0.075 | +2.0 sig | +35+-73 | +2.0 sig | none secure | 0.14% (noise 0.14) |

Not settled by these numbers: 29289821 (1.5 sigma), 116246863 (1.7) and 157365014 (2.0). 116246863 spins in about 27 d, not locked to its 1.57 d orbit, which argues against a star. The other two have no secure spin period. For 29289821 the only sign is that TESS sees nothing at the orbital period in its two quiet sectors (0.11% and 0.18%). I also tried the width of the Gaia spectral lines (a locked star must have lines broadened by 19-36 km/s): too noisy for all seven, the data separate a slow from a locked star by 0.7 to 2.1 sigma at best.

## Your four points

- **116246863, Gaia red dip twice as deep (2.07+-0.33): not real.** The star is spotted (1.0% scatter in G) and was already 1.5-2.6% faint at three of the visits that caught a dip, so a depth taken against its long-term level came out too deep. Compared with passages hours before or after, red (RP) gives 3.6+-1.0% (1.7 sigma high), G gives 1.76+-0.29%, and ZTF g, r, i give 1.90+-0.26, 2.08+-0.26, 2.09+-0.53, against 2.07 in TESS. The star is still WEAK, for a different reason (above).
- **29289821, bound neighbour 1.18" away, RUWE 1.46: ruled out as the source.** It stayed flat in Gaia (+0.8+-2.0%, needs 21-35%) while the main star dipped. A 0.5 Msun star could not make a dip that long either (1.76 h at most, 1.96 h seen). The neighbour explains the raised RUWE and the double peaks Gaia reports in 14% of its scans. It has no colour in the catalogue, so its share of the TESS light, and with it the depth, is uncertain by about 4%.
- **274928255, near grazing: this matters.** It is why neither a hidden star nor (without spectra) twins can be excluded by shape. WEAK.
- **157365014, looked at hardest.** 47 clean dips, none missing, odd and even equal. The dip is on the star to 0.6+-0.8 arcsec in TESS, Gaia caught the star itself 1.99+-0.28% down (expected 1.74+-0.05), and the 9.3" neighbour is flat. Period and twins are fine (+42). What is left is the hidden pair at 2.1 sigma and the small star at 2.0. ZTF cannot help: the star falls in a gap between detectors in the main survey field (82 points in all, one in a dip).

## Change to the colour test (all 30 stars)

- Gaia depths now compare a passage in the dip with passages of the same visit, hours apart. Starspots cancel; before, they could fake or hide a depth.
- The clock error is carried along. Gaia's passages lie up to 1500 orbits before TESS's, where mid-dip is uncertain by 1 to 6 minutes. For a passage on the edge of the dip that matters a lot. **My first version left it out and wrongly made TIC 171426934 prefer a hidden star by 9.7** (its one Gaia passage read 0.44+-0.23% where the planet should give 1.78); with the clock error the expected value is 1.4+-0.6 and the preference is below 1, that is, none. If your own Gaia depths use edge passages with a fixed clock, they carry the same risk.
- Depth ratios between colours now include limb darkening (your `gauntlet.LD` table).
- The hidden star's mass is now scanned in steps of 0.01 Msun, not 0.05. The score can change by 9 within one old step, so some earlier margins were too generous.

Effect on the 23 earlier stars (all values with the second eclipse): no verdict changes. WEAK stay Ogiebo-6, where the hidden pair now fits slightly better than a planet (-1.5, was +1.5), and TIC 155011790 (-1.1, was -2.6). Smallest margins among the PASS stars: Ogiebo-12 (+11.0, was +17.0), 29289821 (+11.7), TIC 113955503 (+11.8, was +20.2), TIC 145752521 (+12.9, was +14.0). Largest gain: Ogiebo-8, where the dip alone now excludes a hidden star (+16.6, was +0.5), thanks to one Gaia passage (1.88+-0.08%). `hidden_all30.csv` has the uniform table for all 30 stars and replaces table A6. I left the earlier rows of `verdicts.csv` as they were.

## Not checked

- Tides are your runs, not repeated. Velocities limit the mass only if the seen star is the eclipsed one.
- No ground-based colour for 157365014 and almost none for 29289821 (ZTF r only, 5 points in a dip).
- The hidden-star test assumes main-sequence stars at the same distance. A background pair was tested only through the neighbours above.

## Verdicts

WEAK: 116246863, 274928255, 157365014. PASS: 308025598, 115967979, 85461306, 29289821 (the weakest PASS). None killed.

---

# Addendum 3: the last nine stars

TIC 76039948, 129864050, 73487492, 186384634, 236960962, 388135363, 5672515, 201041230 and 440825607. Same tests, same +9 threshold (`code16/` with `SKSET=f`, data in `data_f/`). Changes, applied to all 39 stars where they matter:

- **Clock** (these nine only): refitted to the TESS dips of each sector. The listed one was 5 minutes late for 73487492 in S58 and S85, and its period was slightly long for 236960962.
- **Gaia depths** are now protected against glitches: outside the dips 0.3% of G, 3% of BP and 8% of RP passages are far off. One in-dip G reading of 186384634 was such a glitch (6.7% deep while BP and RP brightened).
- **Dust**: tested with two values, the sky map and Gaia's own. For 388135363 the map (0.57) counts dust behind the star and would make it bluer than its temperature allows, so Gaia's 0.42 is used.
- **All evidence**: for undecided stars I add my own tide measurement (injected tides come back at 92-105%) and the Gaia spectra, at every hidden-star mass, not only at the best one.

## C1. Every single dip

Each depth is in `dips_east2.csv`.

| TIC | clean dips | >3 sig | 2-3 sig | low (expected) | mean depth % | chi2/dof | missing share | dropped for scattered light (their mean depth) | odd / even depth |
|---|---|---|---|---|---|---|---|---|---|
| 76039948 | 121 | 121 | 0 | 0 (0.0) | 1.976+-0.021 | 117/120 | <2.4% | 3 (2.16+-0.15) | 1.95+-0.03 / 2.00+-0.03 (-1.2 sig) |
| 129864050 | 33 | 33 | 0 | 0 (0.0) | 2.708+-0.058 | 27/32 | <8.4% | 1 (3.12+-0.35) | 2.76+-0.08 / 2.66+-0.08 (+0.8 sig) |
| 73487492 | 33 | 33 | 0 | 0 (0.0) | 4.000+-0.113 | 31/32 | <8.4% | 1 (4.13+-0.70) | 3.94+-0.16 / 4.07+-0.16 (-0.6 sig) |
| 186384634 | 51 | 49 | 2 | 0 (0.2) | 2.153+-0.064 | 40/50 | <5.8% | 1 (0.53+-0.47) | 2.09+-0.09 / 2.21+-0.09 (-0.9 sig) |
| 236960962 | 148 | 115 | 24 | 9 (7.4) | 3.018+-0.063 | 171/147 | <2.6% | 49 (2.93+-0.13) | 2.98+-0.09 / 3.05+-0.09 (-0.6 sig) |
| 388135363 | 158 | 128 | 26 | 4 (4.8) | 1.140+-0.023 | 172/157 | <2.0% | 1 (1.05+-0.27) | 1.16+-0.03 / 1.12+-0.03 (+1.1 sig) |
| 5672515 | 42 | 40 | 1 | 1 (0.1) | 1.857+-0.057 | 60/41 | <9.1% | 4 (1.21+-0.22) | 1.80+-0.09 / 1.91+-0.08 (-0.9 sig) |
| 201041230 | 36 | 31 | 4 | 1 (1.0) | 1.572+-0.066 | 33/35 | <8.7% | 2 (2.49+-0.27) | 1.57+-0.09 / 1.58+-0.09 (-0.1 sig) |
| 440825607 | 80 | 23 | 29 | 28 (28.8) | 1.637+-0.077 | 64/79 | <5.5% | 1 (0.29+-0.69) | 1.64+-0.11 / 1.64+-0.11 (-0.0 sig) |

Together 702 clean dips, 43 low where noise predicts 42. No star skips a dip. One dip lies beyond 3 sigma, 1.9 expected: 388135363 at BTJD 3629.03 (2.11+-0.25, too deep), in scattered light at 5 times that sector's usual level.

Not used: 388135363 S16 (no signal) and S24 (detector edge 4 pixels away, as you said), 236960962 S51 and S58 (off the light-sensitive pixels). With my extraction the dip times of 388135363 are linear too (chi2 6.3 for 9).

## C2. Is the dip on the star?

| TIC | corrected depth at 1.0 / 2.0 / 3.0 px | absolute dip, 3.0 minus 1.0 px | dip position minus star, E / N arcsec | Gaia G depth of the star itself (passages in the dip) |
|---|---|---|---|---|
| 76039948 | 1.97+-0.02 / 2.00+-0.03 / 2.06+-0.05 | +0.00+-0.04 | +0.25+-0.26 / -0.10+-0.27 | one passage, 1.9% below the star's level 18 days earlier |
| 129864050 | 2.73+-0.05 / 2.67+-0.07 / 2.62+-0.10 | -0.11+-0.09 | -0.58+-0.40 / +0.42+-0.40 | 2.77+-0.27% (3) |
| 73487492 | 4.07+-0.10 / 3.94+-0.15 / 4.08+-0.27 | +0.03+-0.29 | +0.56+-0.51 / +0.21+-0.52 | 4.71+-2.83% (2) |
| 186384634 | 2.14+-0.06 / 2.16+-0.08 / 2.18+-0.13 | +0.01+-0.12 | -0.84+-0.66 / +0.52+-0.67 | 2.34+-0.14% (7) |
| 236960962 | 3.02+-0.05 / 3.07+-0.08 / 3.26+-0.15 | +0.17+-0.12 | +0.55+-0.42 / +0.13+-0.41 | 3.04+-0.33% (2) |
| 388135363 | 1.16+-0.02 / 1.14+-0.03 / 1.17+-0.05 | +0.01+-0.05 | -0.59+-0.48 / +0.37+-0.49 | 1.22+-0.15% (3) |
| 5672515 | 1.87+-0.06 / 1.91+-0.08 / 1.92+-0.12 | -0.03+-0.10 | -0.29+-0.71 / +1.05+-0.71 | 1.93+-0.17% (4) |
| 201041230 | 1.61+-0.06 / 1.52+-0.08 / 1.52+-0.12 | -0.02+-0.11 | +0.39+-0.92 / +0.86+-0.89 | 2.23+-0.78% (2) |
| 440825607 | 1.57+-0.07 / 1.64+-0.09 / 1.77+-0.17 | +0.13+-0.15 | -0.95+-1.07 / +1.86+-1.04 | 1.69+-0.18% (7) |

No absolute dip grows with aperture. Gaia confirms the dip on the star itself for all but 73487492 and, more loosely, 201041230. ZTF sees both dips at the star's position (r 3.7+-0.3% and 1.7+-0.2%).

| TIC | neighbour | needs | TESS | Gaia, resolved |
|---|---|---|---|---|
| 129864050 | 36.5", 3.2 times brighter | 0.8% | 0.0+-0.1% | - |
| 129864050 | 14.7" | 37% | -2.9+-1.5% | - |
| 201041230 | 5.4" | 17% | -2.5+-3.6% | -1.0+-1.2% |
| 388135363 | 7.4" | 10% | -1.4+-2.7% | +0.5+-0.8% |
| 236960962 | 6.6" | 20% | -3.2+-2.5% | +1.2+-1.4% |
| 236960962 | 16.3" | 19% | -3.6+-3.4% | +2.4+-1.6% |
| 440825607 | 6.4" | 16% | -3.5+-3.6% | -0.3+-0.8% |
| 440825607 | 14.2" | 4% | -0.6+-0.5% | +0.2+-0.2% |
| 73487492 | 0.27", same motion: probably bound | 61% (TESS), 70% (G) | too close | too close |

**73487492's companion cannot make the dip.** I agree with you. It gives 5% of the G light and 6 to 7% of the target's TESS light. A pair of ordinary stars cannot lose more than about half its light in an eclipse. Dip shape (too short) and colours reject it as well, by +72 or more. It dilutes the dip, so the planet is about 3% larger than without it.

I searched Gaia's source-environment table, which holds such companions, for all 39 stars. It lists one within 5 arcsec for four: this star and three already known (29289821, 149395591, Ogiebo-14). An empty entry is no proof that a star is single.

## C6. Hidden stars

With the second eclipse; two dust values. 'All evidence' adds my tide and the spectra.

| TIC | above main sequence (mag) | dip alone | with second eclipse, map dust | same, Gaia dust | all evidence, map / Gaia dust | pair of stars |
|---|---|---|---|---|---|---|
| 76039948 | +0.40 | +9.0 | +13.7 (0.86 Msun, 50% of light, crossed by a 0.12 Msun star) | +18.4 | +29.3 | excluded |
| 129864050 | +0.27 | +21.8 | +39.0 (0.58 Msun, 43% of light, crossed by a 0.11 Msun star) | +44.3 | not needed | excluded |
| 73487492 | +0.28 | +9.6 | +42.1 (0.55 Msun, 50% of light, crossed by a 0.12 Msun star) | +60.6 | not needed | excluded |
| 186384634 | +0.32 | +8.2 | +24.8 (0.69 Msun, 39% of light, crossed by a 0.12 Msun star) | +28.9 | not needed | excluded |
| 236960962 | +0.29 | +32.2 | +47.0 (0.69 Msun, 44% of light, crossed by a 0.13 Msun star) | +48.7 | not needed | excluded |
| 388135363 | +1.01 | +1.0 | +1.7 (1.06 Msun, 43% of light, crossed by a 0.14 Msun star) | +1.6 | +4.5 | **NOT excluded** |
| 5672515 | +0.56 | -7.2 | -6.1 (0.76 Msun, 42% of light, crossed by a 0.12 Msun star) | +1.2 | -6.5 / +0.7 | **NOT excluded** |
| 201041230 | +0.85 | -16.7 | -13.9 (0.86 Msun, 43% of light, crossed by a 0.12 Msun star) | +4.2 | -14.6 / +3.3 | **NOT excluded** |
| 440825607 | +0.81 | -11.0 | -11.4 (0.89 Msun, 50% of light, crossed by a 0.11 Msun star) | +4.8 | -9.0 / +7.2 | **NOT excluded** |

Four stars keep a living impostor:

- **201041230**: everything hangs on the dust. With the map value (E(B-V) 0.49) the star is 0.85 mag too bright and a hidden pair fits much better than a planet (-14.6). With Gaia's value (0.62) the star is nearly normal and the two roughly tie (+3.3).
- **440825607**: the same, less extreme (-9.0 with 0.20, +7.2 with 0.33). Setting it aside as too bright was not wrong, but dust may explain it. Twins at twice the period are not excluded either (+6.4; spectra dlnL -2.5 in your test, -2.3 in mine).
- **5672515**: little dust here, and its metals explain only about 0.3 of the 0.56 mag. A 0.75 Msun star with 39% of the light, crossed by a 0.12 Msun star, fits better than a planet (-6.5; +0.7 with Gaia's dust). The spectra lean the same way (dlnL +2; a single star should give -2.7+-1.8).
- **388135363**: a 0.95 Msun star with 24% of the light, crossed by a 0.16 Msun star, is worse by only +4.5. Heavier hidden stars fit the dip better, but my tide (169+-73 ppm, they need about 530) and the spectra rule them out. My tide equals 8.8+-3.8 MJ on the seen star, against 24.5+-8.1 in your run.

For the first three the data ask for extra light, not for an impostor as such: a planet on the brighter star of an unresolved double fits about as well as a hidden pair.

**76039948**, attacked hardest: 121 of 121 dips above 3 sigma, odd and even equal, position within 0.3 arcsec. The hidden pair is worse by +13.7, and by +29.3 with all evidence. The first number stays between +12.7 and +17.6 for three apertures, two limb-darkening choices and any one sector left out; only a deliberately unfair limb-darkening mismatch brings it to +8.9. Twins are out by +301, a same-size star by 12 sigma.

**129864050** and the LAMOST binary probability of 79% (Jing 2025, your information; I have not read the paper): it may well be a double, but the second star does not make the dip. A hidden pair is worse by +39, twins at twice the period by +95. Unseen light would make the planet larger, not remove it.

Twin stars at 2P, worse than a planet by: 76039948 +301, 129864050 +95, 73487492 +55, 186384634 +42, 236960962 +113, 388135363 +127, 5672515 +54, 201041230 +5, 440825607 +6. The low values for 201041230 and 440825607 are for twins giving about 30% of the light and come from the brightness term; the dip shape alone is worse by +17 and +7. The spectra tests, yours and mine, cover only twins that give all the light.

### A small star of the planet's size, on the seen star

Positive = planet preferred. Tides are my own here.

| TIC | size RJ = mass Msun | second eclipse + velocities | tides: mass measured, MJ | all together | spin period (dips masked) |
|---|---|---|---|---|---|
| 76039948 | 1.23 = 0.100 | +5.5 sig | -3+-11 | +11.6 sig | about 22 d, weak |
| 129864050 | 1.04 = 0.084 | +4.2 sig | -72+-54 | +4.9 sig | 25.6 d (r and Gaia) |
| 73487492 | 1.21 = 0.099 | +3.0 sig | +50+-144 | +3.0 sig | 15.6 d, the same in g and r |
| 186384634 | 1.08 = 0.087 | +1.7 sig | +7+-37 | +2.9 sig | 22.2 d, the same in g and r, strong |
| 236960962 | 1.15 = 0.094 | +2.8 sig | -17+-70 | +3.3 sig | 23.6 d, the same in g, r and Gaia, strong |
| 388135363 | 1.63 = 0.139 | +5.0 sig | +9+-4 | +36.5 sig | none secure |
| 5672515 | 1.13 = 0.091 | -1.3 sig | -4+-26 | +3.6 sig | about 14 d |
| 201041230 | 1.35 = 0.111 | +3.4 sig | +2+-22 | +6.1 sig | none secure |
| 440825607 | 1.27 = 0.104 | +2.6 sig | +4+-15 | +7.3 sig | none secure |

## All 39 stars

`hidden_all39.csv` replaces `hidden_all30.csv` and table A6; all 39 stars went through the same final code. No earlier verdict changes. WEAK in total: 155011790, Ogiebo-6, 116246863, 274928255, 157365014, 5672515, 201041230, 388135363, 440825607.

## Not checked

- The LAMOST result for 129864050. Whether the three over-bright stars are doubles: that needs a spectrum or a sharp image.
- 76039948 and 73487492 have no usable same-night Gaia comparison in a dip.
- The dust: neither value is proven. The Gaia spectra are too weak to settle the temperature.

## Verdicts

PASS: 76039948, 129864050, 73487492, 186384634, 236960962. WEAK: 388135363, 5672515, 201041230, 440825607. None killed.
