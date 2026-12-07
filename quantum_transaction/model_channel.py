"""
UMi Street Canyon link model of 3GPP TR 38.901, for the campus instances.
=========================================================================
The square generator picks a UE's candidate APs by a coverage radius and
scores them with a decaying exponential of distance, which is enough for the
scaling claim and says nothing about a radio.  On the campus the positions
are real, so the links are given the 3GPP model for exactly this setting:
small cells mounted at street level among buildings.

What is taken from TR 38.901 (V17.0.0), and from where:

    path loss, LOS and NLOS     Table 7.4.1-1, UMi - Street Canyon
    LOS probability             Table 7.4.2-1, UMi - Street Canyon
    shadow fading               Table 7.4.1-1, log-normal, 4 dB LOS, 7.82 dB NLOS
    heights                     h_BS = 10 m, h_UT = 1.5 m (Table 7.4.1-1 defaults)
    bandwidth, UE noise figure  20 MHz, 9 dB (Table 7.8-1 calibration)

What is not, and why it is simple:

  * LOS is drawn per link from the probability, not traced through the
    buildings.  The basemap is an oblique 3D render, whose roofs are drawn
    displaced from their footprints (see `model_geo.BS_TO_CAMPUS`), so a ray
    traced over it would be wrong in a way that looks right.
  * Shadow fading is independent per link.  TR 38.901 correlates it over
    10-13 m, and UEs on this map are hundreds of metres apart.
  * No interference.  Each AP owns a disjoint RB pool (Sec. III), so a
    UE served on one AP's RB shares it with no other AP.  Counting every other
    AP as co-channel interference instead (reuse 1, full buffer) was tried and
    leaves a UE's second AP at a median 3% of its first's utility: the second
    AP is then the first one's main interferer, and the boundary choice the
    protocol exists to make all but disappears.

  * AP power 30 dBm, a small cell's, not the 44 dBm of the Table 7.8-1
    calibration.  At 44 dBm, with the region first scaled to 372 m between APs, most UEs hear two APs at
    over 20 dB, and 70% of all utilities sit on the 7.4 bit/s/Hz ceiling of
    the 256QAM CQI table: the utilities stop telling the APs apart.

A UE's candidates are the `max_deg` APs it receives most strongly, among the
ones above the access threshold, and its utility for each is the Shannon
spectral efficiency of that link, log2(1 + SNR) in bit/s/Hz.  It is not
capped at the CQI ceiling: at 30 dBm a capped utility still leaves 8% of UEs
with both candidates on the ceiling, a tie the centralized optimum cannot
break, while uncapped the median UE's second AP is worth 55% of its first.
"""

import numpy as np

FC_GHZ = 3.5          # n78, the band the campus operators deploy
H_BS = 10.0           # m
H_UT = 1.5            # m
H_E = 1.0             # m, effective environment height for the breakpoint
P_TX_DBM = 30.0       # over the whole band
BW_HZ = 20e6
NF_DB = 9.0
SF_LOS_DB = 4.0
SF_NLOS_DB = 7.82
SNR_MIN_DB = -6.0     # access threshold

C = 299_792_458.0


def noise_dbm():
    return -174.0 + 10.0 * np.log10(BW_HZ) + NF_DB


def p_los(d2d):
    """Table 7.4.2-1, UMi - Street Canyon."""
    d2d = np.asarray(d2d, float)
    far = 18.0 / np.maximum(d2d, 18.0) + np.exp(-d2d / 36.0) * (
        1.0 - 18.0 / np.maximum(d2d, 18.0))
    return np.where(d2d <= 18.0, 1.0, far)


def pathloss_db(d2d, los, fc_ghz=FC_GHZ, h_bs=H_BS, h_ut=H_UT):
    """Table 7.4.1-1, UMi - Street Canyon, in dB.

    The model is specified from 10 m; nearer links are held at 10 m, which on
    this map only ever touches a UE standing at the foot of its own mast.
    """
    d2d = np.maximum(np.asarray(d2d, float), 10.0)
    d3d = np.sqrt(d2d ** 2 + (h_bs - h_ut) ** 2)
    d_bp = 4.0 * (h_bs - H_E) * (h_ut - H_E) * fc_ghz * 1e9 / C
    pl1 = 32.4 + 21.0 * np.log10(d3d) + 20.0 * np.log10(fc_ghz)
    pl2 = (32.4 + 40.0 * np.log10(d3d) + 20.0 * np.log10(fc_ghz)
           - 9.5 * np.log10(d_bp ** 2 + (h_bs - h_ut) ** 2))
    pl_los = np.where(d2d <= d_bp, pl1, pl2)
    pl_nlos = (35.3 * np.log10(d3d) + 22.4 + 21.3 * np.log10(fc_ghz)
               - 0.3 * (h_ut - 1.5))
    return np.where(los, pl_los, np.maximum(pl_los, pl_nlos))


def links(rng, ue_m, ap_m):
    """Received power (dBm), SNR (dB) and LOS state of every UE-AP link.

    `ue_m`, `ap_m` are positions in metres.  One LOS draw and one shadowing
    draw per link, from `rng`, so an instance stays a function of its seed.
    """
    d2d = np.linalg.norm(ue_m[:, None, :] - ap_m[None, :, :], axis=2)
    los = rng.random(d2d.shape) < p_los(d2d)
    sf = rng.normal(0.0, 1.0, d2d.shape) * np.where(los, SF_LOS_DB, SF_NLOS_DB)
    rx = P_TX_DBM - pathloss_db(d2d, los) - sf
    return rx, rx - noise_dbm(), los


def spectral_efficiency(snr_db):
    """Shannon, bit/s/Hz."""
    return np.log2(1.0 + 10.0 ** (np.asarray(snr_db) / 10.0))


if __name__ == "__main__":
    for d in (20, 50, 100, 200, 400, 800):
        print(f"d={d:4d} m  P_LOS={float(p_los(d)):.2f}  "
              f"PL LOS {float(pathloss_db(d, True)):6.1f} dB  "
              f"NLOS {float(pathloss_db(d, False)):6.1f} dB")
    print(f"noise {noise_dbm():.1f} dBm over {BW_HZ / 1e6:.0f} MHz")
