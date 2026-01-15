from scipy import optimize
import numpy as np

class Make_Up_Flow_Balaner(object):
    def __init__(self) -> None:
        pass

    def solve(self,target_CaO_conversion):   
        # target_CaO_conversion should be less than 0.66, otherwise no result
        X=target_CaO_conversion
        r=optimize.brentq(self._f,-0.1,1,args=(X,),rtol=1e-4)

        results={}
        results["make_up_ratio"]=r
        # results["calcination_fraction"]=X/(r+(1-r)*X) #fcalc
        results["calcination_fraction"]=1  #fcalc 煅烧转化率 1S
        # results["caco3_mole_fraction_calciner_outlet"]=r*(1-X) #Y
        results["caco3_mole_fraction_calciner_outlet"]=0 #Y 煅烧器出口caco3  0
        return results


    def _f(self,make_up_ratio,target_CaO_conversion):
        # correlation between average CaO conversion and make_up ratio
        # reference: https://doi.org/10.1016/j.cej.2009.10.055
        a1=0.1045
        f1=0.9822
        a2=0.7786
        f2=0.7905
        b=0.07709
        r=make_up_ratio
        X=0.1
        X_1=0
        eps=1e-4
        while abs(X-X_1)>eps:
            X_1=X
            # fcalc=X/(r+(1-r)*X)
            fcalc=1
            r0=r*(1-fcalc)/(r+(1-r)*fcalc)
            X=(r+(1-r)*r0)*fcalc*(a1*f1*f1/(r+(1-r)*fcalc*(1-f1))+a2*f2*f2/(r+(1-r)*fcalc*(1-f2))+b/r)
            #X=(r+r0)*fcalc*(a1*f1*f1/(r+fcalc*(1-f1))+a2*f2*f2/(r+fcalc*(1-f2))+b/r)
        return target_CaO_conversion-X

    def solve1(self,target_CaO_conversion):   
        # target_CaO_conversion should be less than 0.66, otherwise no result
        X=target_CaO_conversion
        r=optimize.brentq(self._f1,-0.1,1,args=(X,),rtol=1e-4)

        results={}
        results["make_up_ratio"]=r
        # results["calcination_fraction"]=X/(r+(1-r)*X) #fcalc
        results["calcination_fraction"]=1  #fcalc 煅烧转化率 1
        # results["caco3_mole_fraction_calciner_outlet"]=r*(1-X) #Y
        results["caco3_mole_fraction_calciner_outlet"]=0 #Y 煅烧器出口caco3  0
        return results


    def _f1(self,make_up_ratio,target_CaO_conversion):
        # correlation between average CaO conversion and make_up ratio
        # reference: https://doi.org/10.1016/j.fuel.2012.11.062
        a1=0.1288
        f1=0.9744
        a2=0.7248
        f2=0.7730
        b=0.1666
        r=make_up_ratio
        X=0.1
        X_1=0
        eps=1e-4
        while abs(X-X_1)>eps:
            X_1=X
            # fcalc=X/(r+(1-r)*X)
            fcalc=1
            r0=r*(1-fcalc)/(r+(1-r)*fcalc)
            X=(r+(1-r)*r0)*fcalc*(a1*f1*f1/(r+(1-r)*fcalc*(1-f1))+a2*f2*f2/(r+(1-r)*fcalc*(1-f2))+b/r)
            #X=(r+r0)*fcalc*(a1*f1*f1/(r+fcalc*(1-f1))+a2*f2*f2/(r+fcalc*(1-f2))+b/r)
        return target_CaO_conversion-X
    
    def solve2(self,target_CaO_conversion):   
        # target_CaO_conversion should be less than 0.66, otherwise no result
        X=target_CaO_conversion
        r=optimize.brentq(self._f2,-0.1,1,args=(X,),rtol=1e-4)

        results={}
        results["make_up_ratio"]=r
        # results["calcination_fraction"]=X/(r+(1-r)*X) #fcalc
        results["calcination_fraction"]=1  #fcalc 煅烧转化率 1
        # results["caco3_mole_fraction_calciner_outlet"]=r*(1-X) #Y
        results["caco3_mole_fraction_calciner_outlet"]=0 #Y 煅烧器出口caco3  0
        return results


    def _f2(self,make_up_ratio,target_CaO_conversion):
        # correlation between average CaO conversion and make_up ratio
        # 根据 https://doi.org/10.1016/j.solmat.2023.112593 拟合出的数据
        a1=1.36263
        a2=0.37109
        f1=0.32154
        f2=0.88084
        b=0.40223
        b=0.50903
        r=make_up_ratio
        X=0.1
        X_1=0
        eps=1e-4
        while abs(X-X_1)>eps:
            X_1=X
            # fcalc=X/(r+(1-r)*X)
            fcalc=1
            r0=r*(1-fcalc)/(r+(1-r)*fcalc)
            X=(r+r0)*fcalc*(a1*f1*f1/(r+fcalc*(1-f1))+a2*f2*f2/(r+fcalc*(1-f2))+b/r)
            #X=(r+r0)*fcalc*(a1*f1*f1/(r+fcalc*(1-f1))+a2*f2*f2/(r+fcalc*(1-f2))+b/r)
        return target_CaO_conversion-X
    

    def solve3(self,target_CaO_conversion):   
        # target_CaO_conversion should be less than 0.66, otherwise no result
        X=target_CaO_conversion
        r=optimize.brentq(self._f3,-0.1,1,args=(X,),rtol=1e-4)

        results={}
        results["make_up_ratio"]=r
        # results["calcination_fraction"]=X/(r+(1-r)*X) #fcalc
        results["calcination_fraction"]=1  #fcalc 煅烧转化率 1
        # results["caco3_mole_fraction_calciner_outlet"]=r*(1-X) #Y
        results["caco3_mole_fraction_calciner_outlet"]=0 #Y 煅烧器出口caco3  0
        return results

    def _f3(self,make_up_ratio,target_CaO_conversion):
        # correlation between average CaO conversion and make_up ratio
        # reference: https://doi.org/10.1016/j.est.2023.108199
        k=0.77
        Xr=0.15
        r=make_up_ratio
        X=0.1
        X_1=0
        eps=1e-4
        while abs(X-X_1)>eps:
            X_1=X
            X=(1-Xr)*k*r/(r+(1-k)*(1-r)) + Xr

        return target_CaO_conversion-X
       

if __name__ == '__main__':

    make_up_ratio_values = []
    make_up_ratio_1_values = []
    make_up_ratio_2_values = []

    target_CaO_conversion_values = np.linspace(0.1, 0.65, 56)   
    for target_CaO_conversion in target_CaO_conversion_values:  

        mufb = Make_Up_Flow_Balaner()
        results = mufb.solve(target_CaO_conversion)
        make_up_ratio = results["make_up_ratio"]*100
        results1 = mufb.solve1(target_CaO_conversion)
        if results1["make_up_ratio"] < 0:
            make_up_ratio_1 = 0
        else:
            make_up_ratio_1 = results1["make_up_ratio"]*100
        results2 = mufb.solve2(target_CaO_conversion)
        if results2["make_up_ratio"] < 0:
            make_up_ratio_2 = 0
        else:
            make_up_ratio_2 = results2["make_up_ratio"]*100

        make_up_ratio_values.append(make_up_ratio)  
        make_up_ratio_1_values.append(make_up_ratio_1) 
        make_up_ratio_2_values.append(make_up_ratio_2)   

    formatted = ["X\tr1\tr2\tr3"]
    for a,b,c,d in zip(target_CaO_conversion_values*100,
        make_up_ratio_values,make_up_ratio_1_values,make_up_ratio_2_values):
        formatted.append(f"{a:.1f}\t{b:.3f}\t{c:.3f}\t{d:.3f}")

    result = '\n'.join(formatted)
    print(result)

