from pathlib import Path  
import sys
CaLRepo = Path.cwd().parent.parent.parent
#print(CaLRepo)
sys.path.append(f"{CaLRepo}/utilities/")  #添加路径
from scipy import interpolate
import numpy as np
import pandas as pd
import CoolProp.CoolProp as CP

class Cp0mass_Wrapper(object):
    def __init__(self, flue_gas_composition, deconbonized_rate ) -> None:
        total_mole_frac_ind = flue_gas_composition["co2"] + \
                              flue_gas_composition["n2"] +\
                              flue_gas_composition["o2"]
        self._co2_mole_frac_ind = flue_gas_composition["co2"]/total_mole_frac_ind
        self._n2_mole_frac_ind = flue_gas_composition["n2"]/total_mole_frac_ind
        self._o2_mole_frac_ind = flue_gas_composition["o2"]/total_mole_frac_ind
        norm_flue_gas_composition_industrial={}
        norm_flue_gas_composition_industrial["co2"] = self._co2_mole_frac_ind
        norm_flue_gas_composition_industrial["n2"] = self._n2_mole_frac_ind
        norm_flue_gas_composition_industrial["o2"] = self._o2_mole_frac_ind
        self._norm_flue_gas_composition_s=norm_flue_gas_composition_industrial

        #脱碳后烟气
        total_mole_frac_de = total_mole_frac_ind-flue_gas_composition["co2"]*deconbonized_rate
        self._co2_mole_frac_de = flue_gas_composition["co2"]*(1-deconbonized_rate)/total_mole_frac_de
        self._n2_mole_frac_de = flue_gas_composition["n2"]/total_mole_frac_de
        self._o2_mole_frac_de = flue_gas_composition["o2"]/total_mole_frac_de

        self.f_cao, self.f_caco3,self.h_cao,self.h_caco3,self.s_cao,self.s_caco3,self.h_co2,self.s_co2,\
            self.h_co,self.s_co,self.h_h2o,self.s_h2o,self.h_h2,self.s_h2,self.h_ch4,self.s_ch4 = self._read_solid_properties()

    # T: oC
    # cp: J/kg/K
    # h: kj/kg
    # s: J/kg/K
    def cp0mass(self, material, T, p=1e5):
        material = material.lower()
        if material == "flue_gas_industrial":
            cp = self._cp0mass_flue_gas(T, p)
        elif material == "decarbonized_flue_gas":
            cp = self._cp0mass_decarbonized_flue_gas(T, p)
        elif material == "co2":
            cp = self._cp0mass_co2(T, p)
        elif material == "cao":
            cp = self._cp0mass_cao(T)
        elif material == "caco3":
            cp = self._cp0mass_caco3(T)
        elif material == "water":
            cp = self._cp0mass_water(T, p)
        else:
            raise ValueError(f"Cp0mass of {material} is not supported")
        return cp

    # T: oC
    # cp: J/kg/K
    def cp0mass_mean(self, material, Ti, To, p=1e5, interval=10):
        if To < Ti:
            temp = Ti
            Ti = To
            To = temp
        Ts = self._arange(Ti, To, interval)
        cps = []
        for T in Ts:
            cp = self.cp0mass(material, T, p)
            cps.append(cp)
        cp_mean = np.mean(cps)
        return cp_mean

    def _read_solid_properties(self):
        data_csv = f"{CaLRepo}/data/cp_h_s.csv"
        df = pd.read_csv(data_csv)  #读取文件中的数据
        f_cao = interpolate.interp1d(df["TEMP"], df["CP_CAO"],fill_value="extrapolate")   #生成 温度(℃)-比热容(j/kg-K) 函数
        f_caco3 = interpolate.interp1d(df["TEMP"], df["CP_CACO3"],fill_value="extrapolate")
        h_cao = interpolate.interp1d(df["TEMP"], df["H_CAO"],fill_value="extrapolate")   #生成 温度(℃)-质量焓(kj/kg) 函数 
        h_caco3 = interpolate.interp1d(df["TEMP"], df["H_CACO3"],fill_value="extrapolate")   
        s_cao = interpolate.interp1d(df["TEMP"], df["S_CAO"],fill_value="extrapolate")   #生成 温度(℃)-质量熵(j/kg-K) 函数 
        s_caco3 = interpolate.interp1d(df["TEMP"], df["S_CACO3"],fill_value="extrapolate") 
        h_co2 = interpolate.interp1d(df["TEMP"], df["H_CO2"],fill_value="extrapolate")  
        s_co2 = interpolate.interp1d(df["TEMP"], df["S_CO2"],fill_value="extrapolate")  
        h_co = interpolate.interp1d(df["TEMP"], df["H_CO"],fill_value="extrapolate")  
        s_co = interpolate.interp1d(df["TEMP"], df["S_CO"],fill_value="extrapolate")  
        h_h2o = interpolate.interp1d(df["TEMP"], df["H_H2O"],fill_value="extrapolate")  
        s_h2o = interpolate.interp1d(df["TEMP"], df["S_H2O"],fill_value="extrapolate") 
        h_h2 = interpolate.interp1d(df["TEMP"], df["H_H2"],fill_value="extrapolate")  
        s_h2 = interpolate.interp1d(df["TEMP"], df["S_H2"],fill_value="extrapolate") 
        h_ch4 = interpolate.interp1d(df["TEMP"], df["H_CH4"],fill_value="extrapolate")  
        s_ch4 = interpolate.interp1d(df["TEMP"], df["S_CH4"],fill_value="extrapolate") 
        
        return f_cao, f_caco3,h_cao,h_caco3,s_cao,s_caco3,h_co2,s_co2,h_co,s_co,h_h2o,s_h2o,h_h2,s_h2,h_ch4,s_ch4

    def _cp0mass_cao(self, T):
        cp = float(self.f_cao(T))
        return cp

    def _cp0mass_caco3(self, T):
        cp = float(self.f_caco3(T))
        return cp

    def _h_cao(self,T):
        h = float(self.h_cao(T))
        return h
    
    def _h_caco3(self,T):
        h = float(self.h_caco3(T))
        return h

    def _h_co2(self,T):
        h = float(self.h_co2(T))
        return h
    
    def _h_co(self,T):
        h = float(self.h_co(T))
        return h
    
    def _h_h2o(self,T):
        h = float(self.h_h2o(T))
        return h

    def _h_h2(self,T):
        h = float(self.h_h2(T))
        return h
    
    def _h_ch4(self,T):
        h = float(self.h_ch4(T))
        return h

    def _s_co2(self,T):
        s = float(self.s_co2(T))
        return s

    def _s_co(self,T):
        s = float(self.s_co(T))
        return s

    def _s_h2o(self,T):
        s = float(self.s_h2o(T))
        return s

    def _s_h2(self,T):
        s = float(self.s_h2(T))
        return s
    
    def _s_ch4(self,T):
        h = float(self.s_ch4(T))
        return h

    def _s_cao(self,T):
        s = float(self.s_cao(T))
        return s
    
    def _s_caco3(self,T):
        s = float(self.s_caco3(T))
        return s

    def _cp0mass_co2(self, T, p):
        fluid = 'REFPROP::co2'
        cp = CP.PropsSI('C', 'T', T+273.15, 'P', p, fluid)  # J/kg/k
        return cp

    def _cp0mass_water(self, T, p):
        fluid= 'REFPROP::water'
        cp = CP.PropsSI('C', 'T', T+273.15, 'P', p, fluid)
        return cp

    def _cp0mass_flue_gas(self, T, p):
        fluid = self.get_flue_gas_refprop_name()
        cp = CP.PropsSI('C', 'T', T+273.15, 'P', p, fluid)  # J/kg/k
        return cp

    def get_flue_gas_refprop_name(self):
        fluid = f'REFPROP::co2[{self._co2_mole_frac_ind}]&\
                  nitrogen[{self._n2_mole_frac_ind}]&\
                  oxygen[{self._o2_mole_frac_ind}]'.replace(" ", "")

        return fluid

    def _cp0mass_decarbonized_flue_gas(self, T, p):
        fluid = self.get_decarbonized_flue_gas_refprop_name()
        cp = CP.PropsSI('C', 'T', T+273.15, 'P', p, fluid)  # J/kg/k
        return cp

    def get_decarbonized_flue_gas_refprop_name(self):
        fluid = f'REFPROP::co2[{self._co2_mole_frac_de}]&\
                  nitrogen[{self._n2_mole_frac_de}]&\
                  oxygen[{self._o2_mole_frac_de}]'.replace(" ", "")

        return fluid

    def get_calc_out_gas_refprop_name(self,mole_H2,mole_co):
        mole_total = mole_H2 + mole_co
        mole_H2_frac = mole_H2/mole_total
        mole_co_frac = mole_co/mole_total
        fluid = f'hydrogen[{mole_H2_frac}]&\
                  CO[{mole_co_frac}]'.replace(" ", "")
        return fluid

    
    def cp_camix_mean(self, T1, T2, X):
        cp_cao_mean = self.cp0mass_mean("cao", T1, T2)
        cp_caco3_mean = self.cp0mass_mean("caco3", T1, T2)
        mX=self.convert_X_to_mX(X)  #CaCO3摩尔比例X转化为质量比例mX
        cp_camix_mean = cp_caco3_mean*mX+cp_cao_mean*(1-mX)
        return cp_camix_mean

    def cp_camix(self, T1, X):
        cp_cao = self.cp0mass("cao", T1)
        cp_caco3 = self.cp0mass("caco3", T1)
        mX=self.convert_X_to_mX(X)    
        cp_camix = cp_caco3*mX+cp_cao*(1-mX)
        return cp_camix

    def convert_X_to_mX(self,X):
        M_cao = 56e-3  # kg/mol
        M_caco3 = 100e-3  # kg/mol
        molar_mass=X*M_caco3+(1-X)*M_cao
        mX=X*M_caco3/molar_mass
        return mX

    def _arange(self, start, stop, step=1, endpoint=True):
        arr = np.arange(start, stop, step) #生成等差数列

        if endpoint and arr[-1] != stop:
            arr = np.concatenate([arr, [stop]]) #数列包含终止值

        return arr