# Permeability statistics from Felix's data (docs/felix_parameter), used in docs/onelayer_plan.md. Run: python3 scripts/auxiliary/felix_burgwedel_kphi.py
# Burgwedel final report, Table 4 (p. 19): Wealden sands 2 and 3, 10 wells.
# net thickness [m] (@20% shale) and kh [D*m] lab / overburden-corrected (in brackets in the report)
import math, statistics as st
wells = ["Gb1","Gb2","Gb3","Gb4","Gb5","Gb6","Gb7","Gb8","FuE1","FuE2"]
net2 = [17.8,15.7,21.3,18.3,20.7,23.3,22.1,26.2,23.9,21.5]
net3 = [13.0,17.2,9.6,11.6,20.1,13.7,27.7,19.2,22.9,18.9]
kh2_lab = [2.1,6.0,2.1,5.1,7.8,17.0,0.8,1.7,1.9,5.8]; kh2_cor = [1.2,3.9,1.3,3.3,5.1,11.8,0.4,1.0,1.1,3.7]
kh3_lab = [5.3,4.3,0.3,6.9,5.6,10.3,6.7,1.5,6.1,4.1]; kh3_cor = [3.5,3.7,0.2,4.7,3.6,7.2,4.1,0.9,3.9,2.7]
mD = 9.869233e-16  # m^2
def k_mD(kh, h): return [1000*a/b for a, b in zip(kh, h)]
for lab, kh2, kh3 in (("lab", kh2_lab, kh3_lab), ("overburden-corrected", kh2_cor, kh3_cor)):
    k = k_mD(kh2, net2) + k_mD(kh3, net3)
    lk = [math.log(x) for x in k]
    print(f"{lab:22s} k [mD]: min {min(k):6.1f}  median {st.median(k):6.1f}  max {max(k):6.1f}  "
          f"geo-mean {math.exp(st.mean(lk)):6.1f}  ln-sd {st.stdev(lk):.2f}  -> [m2] median {st.median(k)*mD:.2e}")
    kh = kh2 + kh3
    print(f"{'':22s} kh per sand [D m]: min {min(kh)}  median {st.median(kh)}  max {max(kh)}")
# k-phi relations (Fig. 16), phi in %, k in mD
lab  = lambda phi: 1e-6 * phi**6.5652
corr = lambda phi: 1e-7 * phi**7.1828
for phi in (13, 14, 16, 17, 18, 20, 24):
    print(f"phi={phi:2d}%  k_lab={lab(phi):7.1f} mD  k_corr={corr(phi):7.1f} mD = {corr(phi)*mD:.2e} m2")
print("model nominal kappa 2.39e-13 m2 =", round(2.39e-13/mD,1), "mD; kh =", round(2.39e-13/mD*28.9/1000,2), "D m")
# porosity on the corrected curve that gives the model nominal kappa
phi_nom = (2.39e-13/mD / 1e-7)**(1/7.1828)
print("porosity giving 2.39e-13 on the corrected curve:", round(phi_nom,1), "%")
# local log-slope d ln k / d ln phi = exponent: a +-20% porosity change -> factor on k
print("k ratio for phi*1.2 / phi*0.8 (corrected):", round(1.2**7.1828,2), round(0.8**7.1828,3))
