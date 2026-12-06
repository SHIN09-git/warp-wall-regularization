#!/usr/bin/env python3
"""Polar singularity and anisotropic capacity for the fixed-sphere Alcubierre wall.

Offline, Python 3.10+, NumPy, SciPy and mpmath. Default output is JSON on stdout.
All FEM energies are divided by 32*pi*R (the physical coefficient divides by v^2*R).
The two variational estimates include a conservative quadrature factor for the flux.
Floating-point arithmetic is not interval arithmetic. See the accompanying note.
"""
import argparse
import json
import math
import platform
from importlib.metadata import version
from pathlib import Path

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def transverse_limit(k):
    """Exact 1D formula, with a substitution at the polar endpoint."""
    with mp.workdps(55):
        k = mp.mpf(str(k))
        def integrand(u):
            return u / (2 * mp.log1p((k*k-1)/(u*u*(2-u*u)))) if u else mp.mpf(0)
        return float(mp.quad(integrand, [0, mp.mpf('0.125'), mp.mpf('0.5'), 1]))


def polar_checks(k, decades=(4, 8, 16, 32)):
    """Analytic derivatives, independent numerical differentiation and weighted integrals."""
    with mp.workdps(max(decades)+45):
        k = mp.mpf(str(k))
        d = mp.sqrt(k*k-1)
        s = d/2
        def quantities(delta):
            x = 1-delta
            a2 = delta*(2-delta)
            b2 = d*d+a2
            L = mp.log1p(d*d/a2)/2
            q = -x/b2
            Lprime = x*d*d/(a2*b2)
            return b2, L, q, Lprime
        def value(delta):
            b2, L, _, _ = quantities(delta)
            return mp.log(mp.sqrt(b2)/s)/L
        def slice_energy(delta):
            b2, L, q, Lprime = quantities(delta)
            moments = [2*mp.pi*b2*mp.gammainc(j+1, 0, 2*L)/2**(j+1) for j in range(3)]
            return (moments[0]*(q/L)**2 - 2*moments[1]*q*Lprime/L**3
                    + moments[2]*(Lprime/L**2)**2)
        rows = []
        for exponent in decades:
            delta = min(mp.mpf(1), d*d) * mp.power(10, -exponent)
            b2,L,q,Lprime = quantities(delta)
            H = mp.log(d*d/(2*delta))
            numerator = mp.log(mp.sqrt(b2)/s)
            derivative = q/L - numerator*Lprime/L**2
            derivative_numeric = -mp.diff(value, delta)
            if abs(derivative_numeric/derivative-1) > mp.mpf('1e-35'):
                raise ArithmeticError('Polar derivative diagnostic failed')
            # Check the slice moments directly, integrating over t=log(b/s).
            slice_direct = 2*mp.pi*b2*mp.quad(lambda t: mp.exp(-2*t)*(q/L-t*Lprime/L**2)**2, [0,L])
            if abs(slice_direct/slice_energy(delta)-1) > mp.mpf('1e-35'):
                raise ArithmeticError('Polar slice-moment diagnostic failed')
            # d(delta) = -exp(-z) dz. Factor out the tiny cutoff before integration.
            zmax = mp.log(1/delta)
            split = [mp.mpf(i) for i in range(0,int(zmax),8)] + [zmax]
            truncated = 2*mp.quad(lambda z: delta*mp.exp(-z)*slice_energy(mp.exp(-z)), split)
            rows.append({'delta_over_R': mp.nstr(delta, 6),
                         'fixed_s_derivative_ratio': float(-delta*H**2*derivative/(2*mp.log(2))),
                         'slice_square_ratio': float(delta**2*H**4*slice_energy(delta)/(2*mp.pi*d*d)),
                         'two_pole_truncated_square_ratio': float(H**4*truncated/(4*mp.pi*d*d))})
        return rows


def hard_cap_checks(k, decades=(1,2,4,8,16,32)):
    """Explicit analytic comparison fields and lower cap bounds; no fitted constants."""
    with mp.workdps(max(decades)+45):
        k = mp.mpf(str(k))
        d2 = k*k-1
        def inv_L(delta):
            return 2/mp.log1p(d2/(delta*(2-delta))) if delta else mp.mpf(0)
        results = []
        for power in decades:
            M = mp.mpf(10)**power
            logM = mp.log(M)
            w = 1/M
            m = M-mp.sqrt(M)
            x0, xend = 1-w, 1+1/m
            rho = 1/mp.sqrt(M*logM)
            info = {'M':mp.nstr(M,6)}
            if xend>=k or rho>=mp.sqrt(k*k-(1+w)**2):
                info['status'] = 'cap does not fit this aspect ratio at this M'
                results.append(info)
                continue
            a0 = mp.sqrt(w*(2-w))
            b0, bmin = mp.sqrt(d2+a0*a0), mp.sqrt(k*k-xend*xend)
            L0 = 1/inv_L(w)
            p0 = a0/b0
            inner_bound = x0/(a0*a0*L0) + 1/(a0*mp.log(k))
            outer_bound = m + xend/(bmin*bmin*L0) + 1/(p0*bmin*L0)
            lower = (1-1/logM)**3/(24*M*mp.log(k/rho))
            info['scaled_lower'] = float(12*M*logM*lower)
            info['trial_gradient_bound_over_M'] = float(max(inner_bound,outer_bound)/M)
            if max(inner_bound,outer_bound)<M:
                frozen = w*mp.quad(lambda u: 1/L0-inv_L(w*u),[0,mp.mpf('0.125'),1])
                upper = (frozen+1/(3*m*L0))/8
                if upper<lower:
                    raise ArithmeticError('Hard cap bounds are inconsistent')
                info['scaled_upper'] = float(12*M*logM*upper)
                info['gap_lower'] = float(lower)
                info['gap_upper_by_quadrature'] = float(upper)
                info['gap_upper_elementary'] = float((w/(2*L0**2)+1/(3*m*L0))/8)
                info['status'] = 'upper trial satisfies full gradient cap with slack'
            else:
                info['status'] = 'full gradient upper certificate unavailable at this M'
            results.append(info)
        return results


def gauss_unit(order):
    nodes, weights = leggauss(order)
    return (nodes+1)/2, weights/2


class ShellMesh:
    """Conforming Q1 fields on r in [1,k] and mu=|cos(theta)| in [0,1]."""
    def __init__(self, k, n):
        self.k, self.n = k, n
        self.dr, self.dm = (k-1)/n, 1/n
        i, j = np.indices((n, n))
        self.r0 = (1+self.dr*i).ravel()
        self.m0 = (self.dm*j).ravel()
        first = (i*(n+1)+j).ravel()
        self.corners = first[:,None] + np.array([0, n+1, 1, n+2])
        self.shape = ((n+1)**2,)*2
        grid_i, grid_j = np.indices((n+1,n+1))
        self.r_nodes = 1+self.dr*grid_i.ravel()
        self.mu_nodes = self.dm*grid_j.ravel()
        self.potential_free = ((grid_i>0) & (grid_i<n)).ravel()
        self.stream_free = ((grid_j>0) & (grid_j<n)).ravel()

    def quad(self, order):
        nodes, weights = gauss_unit(order)
        for xi, wx in zip(nodes, weights):
            r = self.r0+self.dr*xi
            for t, wt in zip(nodes, weights):
                mu = self.m0+self.dm*t
                br = np.array([t-1,1-t,-t,t])/self.dr
                bm = np.array([xi-1,-xi,1-xi,xi])/self.dm
                yield r, mu, br, bm, wx*wt*self.dr*self.dm

    def matrices(self):
        # Potential squares are integrated exactly by this rule. On the flux
        # side it only selects a trial stream; the final score uses a higher order.
        # Flux variations vanish on both mu-edges, where the lift is constant.
        blocks = [np.zeros((len(self.corners),4,4)) for _ in range(4)]
        for r, m, br, bm, w in self.quad(4):
            r, m = r[:,None], m[:,None]
            h = (1-m)*(1+m)
            cols = [np.sqrt(h)*(r*br-m*bm), r*m*br+h*bm,
                    (h*bm/r+m*br)/np.sqrt(h), m*bm/r-br]
            for block, col in zip(blocks, cols):
                block += w * col[:,:,None] * col[:,None,:]
        rows = np.repeat(self.corners,4,axis=1).ravel()
        cols = np.tile(self.corners,(1,4)).ravel()
        return [coo_matrix((block.ravel(),(rows,cols)),shape=self.shape).tocsr() for block in blocks]

    def score(self, field, order, stream=False):
        # Differences along cell sides eliminate constant offsets exactly at the axis.
        u00, u10, u01, u11 = field[self.corners].T
        dr0, dr1 = (u10-u00)/self.dr, (u11-u01)/self.dr
        dm0, dm1 = (u01-u00)/self.dm, (u11-u10)/self.dm
        first, second = [], []
        nodes, weights = gauss_unit(order)
        for xi, wx in zip(nodes, weights):
            r = self.r0+self.dr*xi
            um = (1-xi)*dm0+xi*dm1
            for t, wt in zip(nodes, weights):
                m = self.m0+self.dm*t
                h = (1-m)*(1+m)
                ur = (1-t)*dr0+t*dr1
                if stream:
                    y = (h*um/r+m*ur)/np.sqrt(h)
                    x = m*um/r-ur
                else:
                    y = np.sqrt(h)*(r*ur-m*um)
                    x = r*m*ur+h*um
                w = wx*wt*self.dr*self.dm
                first.append(w*np.sum(y*y))
                second.append(w*np.sum(x*x))
        return math.fsum(first), math.fsum(second)


def cubic_stencils(n, nodes, step):
    """Four contiguous nodes per cell. Neighboring cubics share endpoint values."""
    index = np.arange(n)
    start = np.clip(index-1, 0, n-3)
    stencil = start[:,None]+np.arange(4)
    values, derivatives = [], []
    for t in nodes:
        local = index-start+t
        v, dv = [], []
        for j in range(4):
            other = [i for i in range(4) if i!=j]
            denom = math.prod(j-i for i in other)
            a,b,c = (local-i for i in other)
            v.append(a*b*c/denom)
            dv.append((a*b+a*c+b*c)/(step*denom))
        values.append(np.array(v).T)
        derivatives.append(np.array(dv).T)
    return stencil, values, derivatives


def cubic_score(mesh, field, order, stream=False):
    """Conforming bicubic reconstruction of nodal values, scored as a new trial field."""
    n = mesh.n
    nodes, weights = gauss_unit(order)
    ir, vr, dr = cubic_stencils(n,nodes,mesh.dr)
    im, vm, dm = cubic_stencils(n,nodes,mesh.dm)
    block = field.reshape(n+1,n+1)[ir]
    first, second = [], []
    for i, xi in enumerate(nodes):
        r = (1+mesh.dr*(np.arange(n)+xi))[:,None]
        # Subtract the first node for derivatives, enforcing constants exactly.
        radial_value = np.einsum('ij,ijk->ik',vr[i],block)
        radial_deriv = np.einsum('ij,ijk->ik',dr[i],block-block[:,:1,:])
        rv, rd = radial_value[:,im], radial_deriv[:,im]
        valdiff = rv-rv[:,:,:1]
        for j, t in enumerate(nodes):
            m = mesh.dm*(np.arange(n)+t)
            h = (1-m)*(1+m)
            ur = np.einsum('ij,kij->ki',vm[j],rd)
            um = np.einsum('ij,kij->ki',dm[j],valdiff)
            if stream:
                y = (h*um/r+m*ur)/np.sqrt(h)
                x = m*um/r-ur
            else:
                y = np.sqrt(h)*(r*ur-m*um)
                x = r*m*ur+h*um
            w = weights[i]*weights[j]*mesh.dr*mesh.dm
            first.append(w*np.sum(y*y))
            second.append(w*np.sum(x*x))
    return math.fsum(first), math.fsum(second)


def solve_dirichlet(matrix, free, lifting):
    result = lifting.copy()
    reduced = matrix[free][:,free].tocsc()
    rhs = -(matrix @ lifting)[free]
    result[free] += spsolve(reduced, rhs)
    residual = np.max(np.abs((matrix @ result)[free]))
    return result, float(residual)


def row_on_mesh(mesh, mats, eta, order):
    p, z, dp, dz = mats
    potential, pres = solve_dirichlet(p+eta*z, mesh.potential_free,
                                      (mesh.k-mesh.r_nodes)/(mesh.k-1))
    stream, dres = solve_dirichlet(dp+dz/eta, mesh.stream_free, mesh.mu_nodes)
    perp, longitudinal = mesh.score(potential, 3)
    # For smooth solutions high-order interpolation can improve the two trial energies.
    # Keep the better trial independently on each side. Clipping a potential to
    # [0,1] can only lower the Dirichlet energy; the two component estimates below
    # refer to the raw trial and the true minimizer, respectively.
    p_kind = 'bilinear'
    if mesh.n >= 3:
        high_p, high_x = cubic_score(mesh,potential,5)
        if high_p+eta*high_x < perp+eta*longitudinal:
            perp, longitudinal, p_kind = high_p, high_x, 'bicubic'
    dperp, dlong = mesh.score(stream, order, stream=True)
    # Polynomial reciprocal minorants imply D_true <= correction * Q[D].
    # Split 1/(1-mu^2) into the two simple reciprocal factors by partial fractions.
    # On the last mu-cell the numerator cancels the singular (1-mu) denominator.
    rho_r = mesh.dr/(1+mesh.dr)
    correction = 1/((1-rho_r**(order-1))**2*(1-0.5**(2*order-4)))
    d_kind = 'bilinear'
    dissipation = correction*(dperp+dlong/eta)
    if mesh.n >= 3 and order>=7:
        high_p, high_x = cubic_score(mesh, stream, order, stream=True)
        # r^2 denominators multiply polynomials of r-degree <=6. The numerator
        # of the angular reciprocal has degree <=8 in mu; see the note.
        high_corr = 1/((1-rho_r**(order-3))**2*(1-0.5**(2*order-8)))
        if high_corr*(high_p+high_x/eta) < dissipation:
            dissipation, correction, d_kind = high_corr*(high_p+high_x/eta), high_corr, 'bicubic'
    dual = 1/(8*dissipation)
    primal = (perp+eta*longitudinal)/8
    radial = mesh.k/(mesh.k-1)*(2+eta)/24
    if dual > primal + 1e-10 or min(dperp,dlong,perp,longitudinal)<0:
        raise ArithmeticError('Primal-dual energy ordering failed')
    return {'n':mesh.n,'eta':eta,'lower_flux':dual,'upper_potential':primal,
            'potential_trial':p_kind,'flux_trial':d_kind,
            'trial_transverse':perp/8,'trial_longitudinal':longitudinal/8,
            'penalized_radial':radial,'gap':primal-dual,
            'dual_quadrature_factor':correction,
            'potential_residual_inf':pres,'stream_residual_inf':dres,
            'q1_nodal_min':float(potential.min()),'q1_nodal_max':float(potential.max())}



def summarize(data, penalties):
    """Objective bounds, concave secants and the energy-error identity for T(u_eta)."""
    c0, radial = data['C0'], data['radial_C0']
    brackets = {0.: (c0, c0), 1.: (data['isotropic_exact'], data['isotropic_exact'])}
    for r in data['fem']:
        e = r['eta']
        lo, hi = brackets.get(e,(c0,r['penalized_radial']))
        brackets[e] = max(lo,r['lower_flux']), min(hi,r['upper_potential'])
    summary = []
    for eta in sorted(set(penalties)):
        lo,hi = brackets[eta]
        bmin, bmax = 0., (hi-c0)/eta
        for e, (left,right) in brackets.items():
            if e>eta:
                bmin = max(bmin,(left-hi)/(e-eta))
            elif e<eta:
                bmax = min(bmax,(hi-left)/(eta-e))
        for trial in (r for r in data['fem'] if r['eta']==eta):
            error = math.sqrt(max(0,trial['upper_potential']-lo)/eta)
            center = math.sqrt(trial['trial_longitudinal'])
            bmin = max(bmin,max(0,center-error)**2)
            bmax = min(bmax,(center+error)**2)
        tlo, thi = max(c0,lo-eta*bmax), hi-eta*bmin
        if eta<=1:
            thi = min(thi,radial)
        if eta==1:
            bmin=bmax=data['isotropic_exact']/3
            tlo=thi=radial
        if tlo>thi+1e-10 or bmin>bmax+1e-10:
            raise ArithmeticError('Inconsistent transverse or slope estimates')
        summary.append({'eta':eta,'objective_interval':[lo,hi],
                        'longitudinal_interval':[bmin,bmax], 'transverse_interval':[tlo,thi],
                        'physical_reduction_percent':[100*(1-thi/radial),100*(1-tlo/radial)],
                        'original_gain_retained_percent':[100*(radial-thi)/(radial-c0),
                                                          100*(radial-tlo)/(radial-c0)]})
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--aspect', type=float, default=2.)
    parser.add_argument('--grids', type=int, nargs='+', default=[32,64,128,256])
    parser.add_argument('--etas', type=float, nargs='+', default=[0.001,0.01,0.1,0.3,1.])
    parser.add_argument('--neighbors', type=float, nargs='*',
                        default=[0.0005,0.002,0.009,0.011,0.097,0.103,0.294,0.306],
                        help='additional penalties on the finest grid for slope bounds; pass empty to skip')
    parser.add_argument('--dual-order', type=int, default=16)
    parser.add_argument('--output', type=Path, help='write JSON to this path (default stdout)')
    args = parser.parse_args()
    if (not math.isfinite(args.aspect) or args.aspect<=1 or min(args.grids)<2 or
        any(not math.isfinite(e) or e<=0 for e in args.etas+args.neighbors) or args.dual_order<4):
        parser.error('Require finite aspect > 1, grid >= 2, finite eta > 0, dual-order >= 4.')
    k = args.aspect
    c0 = transverse_limit(k)
    data = {'aspect':k,'C0':c0,'radial_C0':k/(12*(k-1)),
            'isotropic_exact':k/(8*(k-1)),'dual_order':args.dual_order,
            'polar':polar_checks(k),'hard_cap':hard_cap_checks(k),'fem':[],
            'versions':{'python':platform.python_version(),**{p:version(p) for p in ('numpy','scipy','mpmath')}}}
    for n in args.grids:
        mesh = ShellMesh(k, n)
        mats = mesh.matrices()
        penalties = sorted(set(args.etas + (args.neighbors if n==max(args.grids) else [])))
        for eta in penalties:
            row = row_on_mesh(mesh,mats,eta,args.dual_order)
            if eta==1 and not row['lower_flux']-1e-10 <= data['isotropic_exact'] <= row['upper_potential']+1e-10:
                raise ArithmeticError('Isotropic exact capacity outside the energy brackets')
            if row['upper_potential'] < c0-1e-10 or row['lower_flux'] > row['penalized_radial']+1e-10:
                raise ArithmeticError('Analytic comparison failed')
            data['fem'].append(row)
    data['summary'] = summarize(data, args.etas)
    output = json.dumps(data,indent=2,allow_nan=False)+'\n'
    if args.output:
        args.output.write_text(output,encoding='utf-8')
    else:
        print(output,end='')


if __name__=='__main__':
    main()
