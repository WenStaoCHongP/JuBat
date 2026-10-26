"""Sparse raw near-zero samples and complete low-rank generalized inertia audit."""
from pathlib import Path
import csv, hashlib, json, sys, time, tomllib
import numpy as np
from scipy import sparse
from scipy.io import mmread
from scipy.sparse.linalg import splu, eigsh, ArpackNoConvergence
from scipy.optimize import brentq

ROOT=Path(__file__).resolve().parents[1]
def write_csv(path,rows):
    if not rows: return
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def rows(path):
    with path.open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))
def infnorm(A):return float(np.max(np.asarray(abs(A).sum(axis=1))))
def dense_norm(A):return float(np.linalg.norm(A,ord=np.inf))
def main():
    out=ROOT/'output'/'diagnose_czm_onset_modes'/sys.argv[1]
    receipt=tomllib.loads((out/'assembly_receipt.toml').read_text())
    manifest=rows(out/'source_manifest_before.csv')
    def identity():
        return all(hashlib.sha256((ROOT/r['path']).read_bytes()).hexdigest()==r['sha256'] for r in manifest)
    assert identity() and receipt['inputs_unchanged'] and receipt['elastic_reference_cholesky_SPD']
    assert tomllib.loads((out/'averaged_metric_cholesky.toml').read_text())['exact_average_metric_SPD']
    B0=mmread(out/'elastic_reference.mtx').tocsc();B=(B0+B0.T)*.5
    bnorm=infnorm(B);lu=splu(B)
    nodes=rows(out/'nodes.csv');xy=np.array([[float(r['x_m']),float(r['y_m'])] for r in nodes])
    free=np.array([int(r['dof'])-1 for r in rows(out/'free_dofs.csv')])
    gg=rows(out/'gp_geometry.csv');target=[r for r in gg if (int(r['coh']),int(r['gp'])) in [(839,2),(840,1)]]
    center=np.mean([[float(r['x_m']),float(r['y_m'])] for r in target],axis=0)
    distance=np.linalg.norm(xy-center,axis=1);total_dofs=len(nodes)*2
    target_set={(839,2),(840,1)};summaries=[];eigrows=[];modeinfo=[];conerows=[]
    def mode_export(name,label,x,lam,kind,A,A0,gp):
        x=x/np.linalg.norm(x)
        full=np.zeros(total_dofs);full[free]=x;uv=full.reshape(-1,2)
        assert np.all(full[np.setdiff1d(np.arange(total_dofs),free)]==0)
        write_csv(out/f'{name}_{label}_nodes.csv',[dict(node=i+1,x_m=xy[i,0],y_m=xy[i,1],ux=uv[i,0],uy=uv[i,1],amplitude=np.linalg.norm(uv[i])) for i in range(len(nodes))])
        openings=[]
        for g in gg:
            n1,n2,n3,n4=[int(g[k])-1 for k in ('n1','n2','n3','n4')]
            N1=(1-float(g['xi']))/2;N2=1-N1
            jump=N1*(uv[n4]-uv[n1])+N2*(uv[n3]-uv[n2])
            dn=jump@np.array([float(g['nx']),float(g['ny'])]);dt=jump@np.array([float(g['tx']),float(g['ty'])])
            openings.append(dict(coh=int(g['coh']),gp=int(g['gp']),x_m=float(g['x_m']),y_m=float(g['y_m']),dn=dn,dt=dt,weight=float(g['weight'])))
        write_csv(out/f'{name}_{label}_gp.csv',openings)
        lookup={(g['coh'],g['gp']):g for g in openings}
        den=sum(g['weight']*(g['dn']**2+g['dt']**2) for g in openings)
        num=sum(g['weight']*(g['dn']**2+g['dt']**2) for g in openings if (g['coh'],g['gp']) in target_set)
        energy=np.sum(uv**2,axis=1)
        ax=A0@x;bx=B0@x
        r=ax-lam*(bx if kind=='generalized' else x)
        relative=np.linalg.norm(r)/(np.linalg.norm(ax)+abs(lam)*np.linalg.norm(bx if kind=='generalized' else x))
        infback=np.linalg.norm(r,np.inf)/((infnorm(A0)+abs(lam)*(bnorm if kind=='generalized' else 1))*np.linalg.norm(x,np.inf))
        modeinfo.append(dict(state=name,mode=label,kind=kind,eigenvalue=lam,original_equation_relative_residual=relative,normwise_backward_error_inf=infback,raw_Rayleigh=float(x@ax),target_weighted_jump_share=num/den if den else 0,node_norm_share_within_1mm=float(energy[distance<=.001].sum()),node_norm_share_within_2mm=float(energy[distance<=.002].sum()),target_max_jump=max(np.hypot(g['dn'],g['dt']) for g in openings if (g['coh'],g['gp']) in target_set)))
        for sign in (-1,1):
            vals=[];tests=[]
            for g in gp:
                if g['boundary']!='true':continue
                d=lookup[(int(g['coh']),int(g['gp']))]
                gamma=sign*(receipt['scale_L_m']/receipt['scale_delta_m'])*(float(g['branch_q_n'])*d['dn']+float(g['branch_q_t'])*d['dt'])
                loading=g['mask_loading']=='true';tests.append(gamma>=0 if loading else gamma<=0);vals.append(gamma)
                conerows.append(dict(state=name,mode=label,sign=sign,coh=g['coh'],gp=g['gp'],specified_loading=loading,damage_driver_direction=gamma,GP_side_consistent=tests[-1]))
            if vals:modeinfo[-1][f'cone_consistent_sign_{sign}']=all(tests)
    for s in receipt['states']:
        name=s['name'];start=time.time();A0=mmread(out/f'{name}.mtx').tocsc();A=(A0+A0.T)*.5
        D=(A-B).tocsc();D.eliminate_zeros();support=np.unique(np.r_[D.nonzero()[0],D.nonzero()[1]])
        # Exact support reconstruction, including every nonzero; dense work is only r by r.
        assert len(support)<=32,f'unexpected broad difference support {len(support)}'
        C=D[support,:][:,support].toarray();E=sparse.csc_matrix((np.ones(len(support)),(support,np.arange(len(support)))),shape=(A.shape[0],len(support)))
        reconstruction=D-E@sparse.csc_matrix(C)@E.T;reconstruction.eliminate_zeros();assert reconstruction.nnz==0
        gp=rows(out/f'{name}_gp.csv');negative_seed=None
        result=dict(state=name,free_dofs=A.shape[0],nnz=A.nnz,symmetrization_change_inf=infnorm(A-A0),difference_support_free_indices=(support+1).tolist(),difference_support_global_dofs=(free[support]+1).tolist(),difference_support_reconstruction_error_inf=0.0)
        if len(support):
            Y=lu.solve(E.toarray());G0=np.asarray(E.T@Y);G=(G0+G0.T)*.5
            rho=np.linalg.norm(B@Y-E.toarray(),np.inf)/(bnorm*np.linalg.norm(Y,np.inf)+1)
            ge,Q=np.linalg.eigh(G);assert ge.min()>0
            S=(Q*np.sqrt(ge))@Q.T;Sinv=(Q*(1/np.sqrt(ge)))@Q.T
            H=np.eye(len(support))+S@C@S;mu,Z=np.linalg.eigh((H+H.T)*.5)
            dense_res=np.linalg.norm(H@Z-Z*mu,axis=0)
            zero_tol=max(1e-8,100*np.finfo(float).eps*np.linalg.norm(H,2),100*dense_res.max())
            # This tolerance is a numerical classification guard, not a rigorous physical error bound.
            result.update(G_lambda_min=ge.min(),G_lambda_max=ge.max(),G_asymmetry_inf=dense_norm(G0-G0.T),reference_solve_backward_error_inf=rho,nonunit_generalized_spectrum=mu.tolist(),unit_complement_dimension=A.shape[0]-len(support),generalized_zero_classification_tolerance=zero_tol,negative_count=int((mu < -zero_tol).sum()),near_zero_count=int((abs(mu)<=zero_tol).sum()),positive_count=int((mu > zero_tol).sum())+A.shape[0]-len(support))
            for j,m in enumerate(mu):
                x=Y@Sinv@Z[:,j];err=np.linalg.norm(A0@x-m*(B0@x))/(np.linalg.norm(A0@x)+abs(m)*np.linalg.norm(B0@x))
                if m < -zero_tol:negative_seed=x/np.linalg.norm(x)
                eigrows.append(dict(state=name,kind='complete_nonunit_generalized',index=j+1,eigenvalue=m,relative_equation_residual=err,dense_reduced_residual=dense_res[j]))
                mode_export(name,f'g{j+1}',x,float(m),'generalized',A,A0,gp)
        else:
            result.update(nonunit_generalized_spectrum=[],unit_complement_dimension=A.shape[0],negative_count=0,near_zero_count=0,positive_count=A.shape[0])
        # These are the eigenvalues nearest zero, never labelled smallest algebraic spectrum.
        try:
            w,V=eigsh(A,k=6,sigma=0.0,which='LM',tol=1e-10,maxiter=600,ncv=30,v0=np.linspace(1,2,A.shape[0]))
            result['raw_near_zero_converged']=True
        except ArpackNoConvergence as exc:
            w,V=exc.eigenvalues,exc.eigenvectors;result['raw_near_zero_converged']=False
        order=np.argsort(w);w,V=w[order],V[:,order]
        result['raw_near_zero_sample']=w.tolist()
        if negative_seed is not None:
            try:
                wn,Vn=eigsh(A,k=1,which='SA',tol=1e-10,maxiter=180,ncv=50,v0=negative_seed)
                result['raw_smallest_algebraic']=float(wn[0])
                mode_export(name,'raw_negative',Vn[:,0],float(wn[0]),'raw',A,A0,gp)
                result['raw_smallest_six_from_complete_inertia_and_near_zero_sample']=sorted([float(wn[0])]+w.tolist())[:6]
            except ArpackNoConvergence as exc:
                result['raw_arpack_sa_status']='bounded ARPACK diagnostic did not converge; model was not solved'
                # Inertia already proves exactly one negative root. For lambda<0,
                # B-lambda I is SPD and the same complete rank-r reduction applies.
                calls=[0]
                def shifted_reduction(lam,vector=False):
                    calls[0]+=1
                    Yl=splu(B-lam*sparse.eye(B.shape[0],format='csc')).solve(E.toarray())
                    Gl=np.asarray(E.T@Yl);Gl=(Gl+Gl.T)*.5
                    eg,Qg=np.linalg.eigh(Gl);assert eg.min()>0
                    Sl=(Qg*np.sqrt(eg))@Qg.T
                    Hs=np.eye(len(support))+Sl@C@Sl
                    ms,Zs=np.linalg.eigh((Hs+Hs.T)*.5)
                    if vector:return Yl@((Qg*(1/np.sqrt(eg)))@Qg.T)@Zs[:,0]
                    return float(ms[0])
                lo=-max(1.0,abs(float(negative_seed@(A@negative_seed)))*2)
                for _ in range(20):
                    if shifted_reduction(lo)>0:break
                    lo*=2
                else:raise RuntimeError('negative raw root not bracketed in bounded low-rank diagnostic')
                lam=brentq(shifted_reduction,lo,0.0,xtol=1e-10,rtol=1e-12,maxiter=60)
                xr=shifted_reduction(lam,True);xr/=np.linalg.norm(xr)
                result.update(raw_smallest_algebraic=float(lam),raw_negative_root_method='unique negative inertia; zero of complete rank-r reduction of A-lambda I',raw_negative_root_sparse_factorizations=calls[0],raw_negative_root_bracket=[lo,0.0],raw_smallest_six_from_complete_inertia_and_near_zero_sample=sorted([float(lam)]+w.tolist())[:6])
                mode_export(name,'raw_negative',xr,float(lam),'raw',A,A0,gp)
        for j,lam in enumerate(w):
            x=V[:,j];rr=A0@x-lam*x
            eqres=np.linalg.norm(rr)/(np.linalg.norm(A0@x)+abs(lam)*np.linalg.norm(x))
            back=np.linalg.norm(rr,np.inf)/((infnorm(A0)+abs(lam))*np.linalg.norm(x,np.inf))
            eigrows.append(dict(state=name,kind='raw_nearest_zero_sample',index=j+1,eigenvalue=lam,relative_equation_residual=eqres,dense_reduced_residual='',backward_error_inf=back))
            if j<2:mode_export(name,f'raw{j+1}',x,float(lam),'raw',A,A0,gp)
        result['elapsed_seconds']=time.time()-start;summaries.append(result)
        print(name,json.dumps(result),flush=True)
    # CSV union columns because boundary applicability differs by state.
    for path,data in [('eigenpairs.csv',eigrows),('mode_metrics.csv',modeinfo),('mode_cone_directions.csv',conerows)]:
        keys=list(dict.fromkeys(k for r in data for k in r));write_csv(out/path,[{k:r.get(k,'') for k in keys} for r in data])
    assert identity()
    (out/'spectral_results.json').write_text(json.dumps(dict(states=summaries,source_identity_83_unchanged=True,raw_coordinate='dimensionless production displacement',raw_spectrum_scope='six eigenpairs nearest zero; complete inertia from generalized low-rank spectrum',generalized_metric='p0 undamaged frozen elastic Kff; SPD Cholesky confirmed in Julia',zero_tolerance_scope='numerical classification guard, not rigorous forward-error bound'),indent=2))
    (out/'executed_analysis.py').write_bytes(Path(__file__).read_bytes())
main()
