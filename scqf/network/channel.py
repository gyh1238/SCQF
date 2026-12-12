import numpy as np

FC_GHZ = 3.5
H_BS = 10.0
H_UT = 1.5
H_E = 1.0
P_TX_DBM = 30.0
BW_HZ = 20e6
NF_DB = 9.0
RX_MIN_DBM = -93.0

C = 299_792_458.0


def noise_dbm():
    return -174.0 + 10.0 * np.log10(BW_HZ) + NF_DB


def p_los(d2d):
    d2d = np.asarray(d2d, float)
    far = 18.0 / np.maximum(d2d, 18.0) + np.exp(-d2d / 36.0) * (
        1.0 - 18.0 / np.maximum(d2d, 18.0))
    return np.where(d2d <= 18.0, 1.0, far)


def pathloss_db(d2d, los, fc_ghz=FC_GHZ, h_bs=H_BS, h_ut=H_UT):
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
    p = p_los(d2d)
    return p * pathloss_db(d2d, True) + (1.0 - p) * pathloss_db(d2d, False)


def links(ue_m, ap_m):
    d2d = np.linalg.norm(ue_m[:, None, :] - ap_m[None, :, :], axis=2)
    rx = P_TX_DBM - mean_pathloss_db(d2d)
    return rx, rx - noise_dbm()


def spectral_efficiency(snr_db):
    return np.log2(1.0 + 10.0 ** (np.asarray(snr_db) / 10.0))
