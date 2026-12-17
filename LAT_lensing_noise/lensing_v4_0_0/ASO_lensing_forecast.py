"""
Script to compute QE and iterative N0 bias for ASO post-ILC noise curves

Louis Legrand, 27 oct. 2025
Updated 16 Dec. 2026 
"""


import numpy as np
import healpy as hp
import matplotlib.pyplot as plt
import healpy as hp
import plancklens 
from plancklens import utils
import os 
from os.path import join as  opj
from delensalot.biases.iterative_biases import IterativeBiases
from delensalot.utility.utils_plot import set_mpl, bnd
import camb

set_mpl(usetex=False)

# Load fiducial spectra (FFP10 cosmology)
cls_path = opj(os.path.dirname(plancklens.__file__), 'data', 'cls')
cls_unl = utils.camb_clfile(opj(cls_path, 'FFP10_wdipole_lenspotentialCls.dat'))
cls_len = utils.camb_clfile(opj(cls_path, 'FFP10_wdipole_lensedCls.dat'))

labels_key={
    'ptt':'TT', 
    'p_p':'Pol',
    'p':'MV'
}


def w(ell):
    return (ell*(ell+1))**2/4

def f(ell):
    return ell*(ell+1)/2/np.pi


lmax = 6900

# CMB multipoles used for the lensing reconstruction
lmax_ivf =(3000, 5000, 5000)
lmin_ivf = 30

# Multipole up to which we reconstruct the lensing potential
# IterativeBiases needs max(lmax_ivf) <= lmax_qlm <= lmax_box (5000 by default)
lmax_qlm = 4096 

# Minimum multipole of the flat-sky box used for N1: lower is more accurate, but the cost scales as 1/lmin_box^2
lmin_box = 20

# Sky fraction
fsky = 0.4

# Binning scheme for the lensing covariance
lmin_bnd = 100
lmax_bnd = 3000
step = 175
edges = np.arange(lmin_bnd, lmax_bnd+1, step)
ellb = (edges[1:]+ edges[:-1])/2

# Fiducial spectra
ClTT = cls_len['tt'][:lmax+1]
ClEE = cls_len['ee'][:lmax+1]
ClBB = cls_len['bb'][:lmax+1]

NlTT = {}
NlEE = {}
NlBB = {}

# Load Colin ASO noise curves
nl_tt_yy_colin = np.loadtxt('colin_ASO_noises/SOV3_T_default1-4-2_noisecurves_deproj0_SENS2_mask_16000_ell_TT_yy_39GHzfix_ext15yrs.txt').T
nl_ee_bb_colin = np.loadtxt('colin_ASO_noises/SOV3_pol_default1-4-2_noisecurves_deproj0_SENS2_mask_16000_ell_EE_BB_ext15yrs.txt').T


NlTT['ASO ILC'] = np.zeros(lmax+1)
NlEE['ASO ILC'] = np.zeros(lmax+1)
NlBB['ASO ILC'] = np.zeros(lmax+1)

NlTT['ASO ILC'][40:] = nl_tt_yy_colin[1][:lmax+1-40]
NlEE['ASO ILC'][10:] = nl_ee_bb_colin[1][:lmax+1-10]
NlBB['ASO ILC'][10:] = nl_ee_bb_colin[2][:lmax+1-10]

# Load nominal SO noise curves from https://github.com/simonsobs/so_noise_models/tree/master/LAT_comp_sep_noise/v3.1.0
so_noise_path = os.path.expanduser('~/code/so_noise_models/LAT_comp_sep_noise/v3.1.0')
so_noise_tt = np.loadtxt(opj(so_noise_path, 'SO_LAT_Nell_T_atmv1_goal_fsky0p4_ILC_CMB.txt')).T

so_noise_ee = np.loadtxt(opj(so_noise_path, 'SO_LAT_Nell_P_goal_fsky0p4_ILC_CMB_E.txt')).T
so_noise_bb = np.loadtxt(opj(so_noise_path, 'SO_LAT_Nell_P_goal_fsky0p4_ILC_CMB_B.txt')).T

NlTT['SO ILC'] = np.zeros(lmax+1)
NlTT['SO ILC'][40:] = so_noise_tt[1][:lmax+1-40]

NlEE['SO ILC'] = np.zeros(lmax+1)
NlEE['SO ILC'][10:] = so_noise_ee[1][:lmax+1-10]

NlBB['SO ILC'] = np.zeros(lmax+1)
NlBB['SO ILC'][10:] = so_noise_bb[1][:lmax+1-10]


def main():
    # Computing N0 for QE and iterative estimators, for TT, Pol and MV

    qe_keys = ['ptt', 'p_p', 'p']
    cls_cmb_filt = {'tt':cls_len['tt'], 'te':cls_len['te'], 'ee':cls_len['ee'], 'bb':cls_len['bb'], 'pp':cls_unl['pp']}
    cls_cmb_dat = cls_cmb_filt

    N0 = {}
    N1 = {}


    N0_it = {}
    N1_it = {}
    itermax = 5 
    version = ''

    for k in ['SO ILC', 'ASO ILC']:
        print(k)
        lib_dir = f"so_noise_lat_goal_{k}_lT{lmin_ivf}-{lmax_ivf[0]}_lE{lmin_ivf}-{lmax_ivf[1]}_lB{lmin_ivf}-{lmax_ivf[2]}_lminbox{lmin_box}" + f"_{version}"*(version != '')
        cls_noise_filt = {'tt':NlTT[k], 'ee':NlEE[k], 'bb':NlBB[k]}

        itbias = IterativeBiases(nlev_t=None, nlev_p=None, beam_fwhm=None,
                                 lmin_ivf=lmin_ivf, lmax_ivf=lmax_ivf, lmax_qlm=lmax_qlm,
                                 cls_unl_fid=cls_unl, cls_noise_fid=cls_noise_filt, lib_dir=lib_dir,
                                 use_grad_cls=True, use_grad_weights=True, # Gradient-lensed spectra in the responses and in the QE weights
                                 lmin_box=lmin_box, lmax_box=lmax_qlm)

        N0[k] = {}
        N1[k] = {}
        N0_it[k] = {}
        N1_it[k] = {}
        for qe_key in qe_keys:
            N0[k][qe_key], N1[k][qe_key], _, _ = itbias.get_n0_n1(qe_key, 0, version=version)
            N0_it[k][qe_key], N1_it[k][qe_key], _, _ = itbias.get_n0_n1(qe_key, itermax, version=version)

    # Save the ASO N0 (nlkk) and N1 (n1kk) curves, in C_L^kappakappa units
    # N1 is interpolated between L=2 and L=50*(lmax_qlm//50), and is zero outside this range
    ell = np.arange(lmax_qlm+1)
    for name, nqe, nit in zip(['nlkk', 'n1kk'], [N0, N1], [N0_it, N1_it]):
        for est, nl in zip(['qe', 'it'], [nqe['ASO ILC'], nit['ASO ILC']]):
            np.savetxt(
                f'{name}_ASO_deproj0_goal_fsky0p4_{est}_lT{lmin_ivf}-{lmax_ivf[0]}_lP{lmin_ivf}-{lmax_ivf[1]}.dat',
                np.array([ell, w(ell)*nl['ptt'][ell], w(ell)*nl['p_p'][ell], w(ell)*nl['p'][ell]]).T,
                header='ell, TT, Pol, MV'
            )

    # Plot ILC noises  
    ls = np.arange(lmax_qlm+1)

    for qe_key in qe_keys:
        plt.figure()
        p = plt.plot(ls, w(ls)*N0['SO ILC'][qe_key][ls], ls='--')
        plt.plot(ls, w(ls)*N0_it['SO ILC'][qe_key][ls], label='SO', c=p[0].get_color())

        p = plt.plot(ls, w(ls)*N0['ASO ILC'][qe_key][ls], ls='--')
        plt.plot(ls, w(ls)*N0_it['ASO ILC'][qe_key][ls], label='ASO', c=p[0].get_color())

        plt.plot(ls, w(ls)*cls_unl['pp'][ls], c='k')

        # Add dummy handles for line styles in legend
        qe_line = plt.Line2D([], [], color='gray', ls='--', label='QE')
        map_line = plt.Line2D([], [], color='gray', ls='-', label='Iter')
        # Combine both legends
        handles, leg_labels = plt.gca().get_legend_handles_labels()
        handles.extend([qe_line, map_line])
        plt.legend(handles=handles, loc='best', ncol=2)

        plt.loglog()
        plt.ylim(1e-8, 6e-7)
        plt.xlabel(r'$L$')
        plt.ylabel(r'$C_L^{\kappa \kappa}$')
        plt.title(f'CMB lensing noise per mode, {labels_key[qe_key]}')
        plt.savefig(f'nlkk_aso_{qe_key}.png', bbox_inches='tight')
        plt.savefig(f'nlkk_aso_{qe_key}.pdf', bbox_inches='tight')

        plt.show()


    # Get covariance matrices
    cov_bnd = {}
    snr_bnd = {}

    cov_bnd_it = {}
    snr_bnd_it = {}


    for k in ['SO ILC', 'ASO ILC']:
        cov_bnd[k] = {}
        snr_bnd[k] = {}
        cov_bnd_it[k] = {}
        snr_bnd_it[k] = {}
        for qe_key in qe_keys:
            cov_bnd[k][qe_key], snr_bnd[k][qe_key] = gauss_cov_snr(N0[k][qe_key], N1[k][qe_key], fsky, lmax_bnd,  edges, cls_unl['pp'], w)
            cov_bnd_it[k][qe_key], snr_bnd_it[k][qe_key] = gauss_cov_snr(N0_it[k][qe_key], N1_it[k][qe_key], fsky, lmax_bnd,  edges, cls_unl['pp'], w)
            
    cov_bnd['cosvar'], _ = gauss_cov_snr(N0[k][qe_key]*0, N1[k][qe_key]*0, fsky, lmax_bnd,  edges, cls_unl['pp'], w)       

    ls = np.arange(lmax_qlm+1)
    snr_ll = {}
    snr_ll_it = {}

    for k in ['SO ILC', 'ASO ILC']:
        snr_ll[k] = {}
        snr_ll_it[k] = {}
        for qe_key in qe_keys:
            cov_gauss_ll = 1/(2*ls+1)/ fsky * 2 * ((cls_unl['pp'][:lmax_qlm+1] + N0[k][qe_key][:lmax_qlm+1] + N1[k][qe_key][:lmax_qlm+1])*w(ls))**2
            cov_gauss_ll_it = 1/(2*ls+1)/ fsky * 2 * ((cls_unl['pp'][:lmax_qlm+1] + N0_it[k][qe_key][:lmax_qlm+1] + N1_it[k][qe_key][:lmax_qlm+1])*w(ls))**2
            snr_ll[k][qe_key] = np.zeros(lmax_qlm+1)
            snr_ll_it[k][qe_key] = np.zeros(lmax_qlm+1)
            for i in range(lmin_bnd, lmax_bnd+1):
                snr_ll[k][qe_key][i] = np.sqrt(np.sum((cls_unl['pp'][lmin_bnd:i+1]*w(ls[lmin_bnd:i+1]))**2 * 1./(cov_gauss_ll[lmin_bnd:i+1])))
                snr_ll_it[k][qe_key][i] = np.sqrt(np.sum((cls_unl['pp'][lmin_bnd:i+1]*w(ls[lmin_bnd:i+1]))**2 * 1./(cov_gauss_ll_it[lmin_bnd:i+1])))            

    _ellb, cpp_bnd, _ = bnd(cls_unl['pp'],  lmin_bnd, lmax_bnd, edges, w)
    
    labels= {'SO ILC': 'SO', 'ASO ILC':'Advanced SO'}

    print('SNR up to lmax =', lmax_bnd)
    for k in ['SO ILC', 'ASO ILC']:
        for qe_key in qe_keys:
            print(labels[k], 'QE', labels_key[qe_key], f'{snr_ll[k][qe_key][lmax_bnd]:.0f}')
            print(labels[k], 'MAP', labels_key[qe_key], f'{snr_ll_it[k][qe_key][lmax_bnd]:.0f}')


    # Get Camb to plot neutrino mass impact on Clpp
    pars = camb.CAMBparams()
    pars.InitPower.set_params(As=2e-9, ns=0.965)
    pars.set_for_lmax(lmax_qlm, lens_potential_accuracy=2)
    cl = {}
    mnus = [0., 0.03, 0.06, 0.09, 0.12]
    for mnu in mnus[1:]:
        pars.set_cosmology(H0=67.5, ombh2=0.022, omch2=0.122, mnu=mnu)
        
        results = camb.get_results(pars)
        cl[mnu] = results.get_lens_potential_cls(lmax=lmax_qlm, raw_cl=True)[:, 0]

    # Get the massless neutrino case
    pars.omnuh2=0
    results = camb.get_results(pars)
    cl[0] = results.get_lens_potential_cls(lmax=lmax_qlm, raw_cl=True)[:, 0]


    # Plot 

    fig, axs = plt.subplots(2, 1, figsize=(8, 10), sharex=False)
    colors = [
        'grey',
        "#009E73",  # teal / greenish
        "#56B4E9"   # light blue
    ]

    colors_red = plt.cm.Reds(np.linspace(0.4, 1.0, 5))  # skip very light whites

    for mnu, c in zip(mnus, colors_red):
        axs[0].plot(ls, w(ls)*cl[mnu][ls], label=rf'$\sum m_\nu = {mnu*1000:.0f} \, meV$', c=c)

    for k, c in zip(['SO ILC', 'ASO ILC'], colors):
        for qe_key in ['p']:
            axs[0].bar(ellb, 2*np.sqrt(cov_bnd_it[k][qe_key]), width=step-10, 
                    bottom=cl[0.06][ellb.astype('int')]*w(ellb.astype('int'))-np.sqrt(cov_bnd_it[k][qe_key]), 
                    alpha=0.8, label=k, color=c)

    axs[0].set_yscale('log')

            
    axs[0].bar(ellb, 2*np.sqrt(cov_bnd['cosvar']), width=step-10, 
            bottom=cl[0.06][ellb.astype('int')]*w(ellb.astype('int'))-np.sqrt(cov_bnd['cosvar']), 
            label='Cosmic variance', color=colors[2])


    delta_cl = {}
    mnus = [0]+mnus[1:]
    for mnu, c in zip(mnus, colors_red):
        delta_cl[mnu] =  (cl[mnu][ls]-cl[0][ls])/cl[0][ls]
        axs[1].plot(ls, delta_cl[mnu], label=rf'$\sum m_\nu = {mnu*1000:.0f} \, {{\rm meV}}$', c=c)


    # Save handles/labels for neutrino mass legend
    handles_mnu, labels_mnu = plt.gca().get_legend_handles_labels()
    for k, c in zip(['SO ILC', 'ASO ILC'], colors):
        for qe_key in ['p']:
            axs[1].bar(ellb, 2*np.sqrt(cov_bnd_it[k][qe_key])/cpp_bnd, width=step-10, 
                    bottom=-np.sqrt(cov_bnd_it[k][qe_key])/cpp_bnd+delta_cl[0.06][ellb.astype('int')], 
                    alpha=0.8, label=labels[k], color=c)
            
        
    axs[1].bar(ellb, 2*np.sqrt(cov_bnd['cosvar'])/cpp_bnd, width=step-10, 
            bottom=-np.sqrt(cov_bnd['cosvar'])/cpp_bnd+delta_cl[0.06][ellb.astype('int')], 
            label='Cosmic variance', color=colors[2])


    handles_exp, labels_exp = plt.gca().get_legend_handles_labels()
    handles_exp, labels_exp = handles_exp[-3:], labels_exp[-3:]

    # --- combine both legends as separate boxes ---
    leg1 = axs[0].legend(handles_mnu, labels_mnu,
                    loc='upper right', fontsize=12, title_fontsize=12, frameon=True, ncol=1)
    axs[0].add_artist(leg1)

    leg2 = axs[0].legend(handles_exp, labels_exp, 
                    loc='lower left', fontsize=12, title_fontsize=12, frameon=True)

    axs[1].set_ylim(-0.1, 0.1)
    axs[1].set_xlim(0, 2500)
    axs[0].set_xlim(0, 2500)
        
    axs[0].set_xlabel('$L$')
    axs[0].set_ylabel(r'$(L(L+1))^2 C_L^{\phi\phi}/4$')
    axs[1].set_xlabel('$L$')
    axs[1].set_ylabel(r'$\Delta C_L^{\phi\phi}(\sum m_\nu) / C_L^{\phi\phi}(0 \, {\rm meV})$')

    plt.savefig('ASO_lensing_neutrinomass.png', bbox_inches='tight')
    plt.savefig('ASO_lensing_neutrinomass.pdf', bbox_inches='tight')

    plt.show()

def gauss_cov_snr(N0, N1, fsky, lmax_qlm, edges, cpp_fid, w=lambda ell:(ell*(ell+1))**2/4 ):
    """Computes the Gaussian covariance 
    
    Args: 
        cov_diag: Predicted covariance (= Cpp + N0 + N1), without binning
        fsky: sky fraction 
        lmax_qlm: max multipole 
        edges: Bin edges
        cpp_fid: Fiducial Clpp, for the SNR estimate
        w: weight function 
        
    Return:
        cov_gauss: Predicted Gaussian covariance (diagonal)
    """
    bl = edges[:-1]
    bu = edges[1:]-1
    nbins = len(edges) -1
    ls = np.arange(lmax_qlm+1)
    cov_gauss_ll = 1/(2*ls+1)/ fsky * 2 * ((cpp_fid[:lmax_qlm+1] + N0[:lmax_qlm+1] + N1[:lmax_qlm+1])*w(ls))**2
    cov_gauss = np.zeros(nbins)
    for i in range(nbins):
        if bu[i] < lmax_qlm+1:
            ii, = np.where((ls >= bl[i]) & (ls <= bu[i]))
            _dell = bu[i] - bl[i]
            cov_gauss[i] = np.sum(cov_gauss_ll[ls[ii]]) / _dell**2 
    
    snr_gauss = np.zeros(nbins)
    _, cpp_prior_bnd, _ = bnd(cpp_fid, 0, lmax_qlm, edges, w)
    

    
    for i in range(nbins):
        snr_gauss[i] = np.sqrt(np.sum(cpp_prior_bnd[:i+1]**2 * 1./(cov_gauss[:i+1])))
        
    return cov_gauss, snr_gauss

if __name__ == '__main__':
    main()
