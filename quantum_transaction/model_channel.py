"""
UMi Street Canyon link model of 3GPP TR 38.901, for the campus instances.
=========================================================================
The square generator picks a UE's candidate APs by a coverage radius and
scores them with a decaying exponential of distance, which is enough for the
scaling claim and says nothing about a radio.  On the campus the positions
are real, so the links are given the 3GPP model for exactly this setting:
small cells mounted at street level among buildings.

What is taken from TR 38.901, and from where:

    path loss, LOS and NLOS     Table 7.4.1-1, UMi - Street Canyon
    LOS probability             Table 7.4.2-1, UMi - Street Canyon
    heights                     h_BS = 10 m, h_UT = 1.5 m

A link has its mean path loss: the LOS and NLOS losses in dB, averaged with
the LOS probability at that distance.  No shadow fading and no LOS state is
drawn, so received power depends on distance alone, as in coverage planning.
(Drawing both per link was tried: it hands a UE candidates up to 1 km away
past nearer APs, and the map cannot be read.)

An AP covers a UE whose received power reaches `RX_MIN_DBM`, which puts the
coverage edge near 1.2 AP spacings at `g=5` -- the radius the square uses.  A
UE's candidates are the strongest `max_deg` of the APs covering it, and the
utility of each is the Shannon spectral efficiency log2(1 + SNR), bit/s/Hz.
AP power is 30 dBm, a small cell's.  There is no interference term: in this
instance model the RBs of different APs are distinct resources.
"""

import numpy as np

FC_GHZ = 3.5          # n78, the band the campus operators deploy
H_BS = 10.0           # m
H_UT = 1.5            # m
H_E = 1.0             # m, effective environment height for the breakpoint
P_TX_DBM = 30.0       # over the whole band
BW_HZ = 20e6
NF_DB = 9.0
RX_MIN_DBM = -93.0    # coverage threshold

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


def mean_pathloss_db(d2d):
    """LOS and NLOS path loss averaged with the LOS probability, dB."""
    p = p_los(d2d)
    return p * pathloss_db(d2d, True) + (1.0 - p) * pathloss_db(d2d, False)


def links(ue_m, ap_m):
    """Received power (dBm) and SNR (dB) of every UE-AP link, from metres."""
    d2d = np.linalg.norm(ue_m[:, None, :] - ap_m[None, :, :], axis=2)
    rx = P_TX_DBM - mean_pathloss_db(d2d)
    return rx, rx - noise_dbm()


def spectral_efficiency(snr_db):
    """Shannon, bit/s/Hz."""
    return np.log2(1.0 + 10.0 ** (np.asarray(snr_db) / 10.0))


if __name__ == "__main__":
    for d in (20, 50, 100, 200, 400, 800):
        print(f"d={d:4d} m  P_LOS={float(p_los(d)):.2f}  "
              f"PL LOS {float(pathloss_db(d, True)):6.1f} dB  "
              f"NLOS {float(pathloss_db(d, False)):6.1f} dB")
    print(f"noise {noise_dbm():.1f} dBm over {BW_HZ / 1e6:.0f} MHz")
