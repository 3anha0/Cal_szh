import os
import sys
CaLRepo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# print(CaLRepo)
sys.path.append(f"{CaLRepo}/utilities/")

import math
import numpy as np
import CoolProp.CoolProp as CP

from Cp0massWrapper import Cp0mass_Wrapper
from pyMakeUpFlowBalaner import Make_Up_Flow_Balaner
from pyPinchPointAnalyzer import Pinch_point_analyzer

M_cao = 56e-3  # kg/mol
M_caco3 = 100e-3  # kg/mol
M_CO2 = 44e-3  # kg/mol

class CarbonatorSide(object):
    def __init__(self, parameters) -> None:
        self._pw = Cp0mass_Wrapper(parameters["flue_gas_composition"], 
                                   parameters["decarbonized_rate"])

        self._flue_gas_composition = self._pw._norm_flue_gas_composition_s
        self._decarbonized_rate = parameters["decarbonized_rate"]
        self._isentropic_eff_fan = parameters["isentropic_eff_fan"]   #风机等熵效率
        self._mechanical_eff = parameters["mechanical_eff"]  #机械效率
        self._flue_gas_pressure_loss_ratio = parameters["flue_gas_pressure_loss_ratio"]  #烟气压力损失率
        self._decarbon_flue_gas_pressure_loss_ratio = parameters["decarbon_flue_gas_pressure_loss_ratio"] #脱碳烟气压力损失率
        self._carbonator_pressure_loss=parameters["carbonator_pressure_loss"] #碳酸化器压力损失

        self._vol_rate_flue_gas = parameters["vol_rate_flue_gas"]   # m3/s
        self._T_flue_gas_i = parameters["T_flue_gas"] 
        self._T_carb = parameters["T_carb"]

        self._cao_conversion = parameters["cao_conversion"]
        self._carbonator_eff = parameters["carbonator_eff"]  #碳酸化器效率
        self._convey_consumption = parameters["convey_consumption"]
        self._storage_carbonator_distance = parameters["storage_carbonator_distance"]
        self._cooling_eff = parameters["cooling_eff "] #
        self._delta_T_pinch = parameters["delta_T_pinch"]
        self._p_amb = parameters["p_amb"]  #环境压力
        self._T_amb = parameters["T_amb"]  #环境温度
        self._p_flue_gas_i = self._p_amb
        self._delta_H_Tref = -178e3  # J/mole CaO 标准摩尔焓
        self._delta_h = 3178.6*1000  # J/kg CaO
        #self._HTCW=parameters["HTCW"]
        #self._HRCP=parameters["HRCP"]


    def solve(self, inputs):
        results = {}
        results["flue_gas_composition"] = self._flue_gas_composition
        results["deconbonized_rate"] = self._decarbonized_rate
        results["vol_rate_flue_gas"]=self._vol_rate_flue_gas 
        results["T_carb"] = self._T_carb
        results["p_amb"] = self._p_amb
        results["T_amb"] = self._T_amb
        results["T_delta_pinch"] = self._delta_T_pinch
        results["T_flue_gas_in"] = self._T_flue_gas_i
        results["p_flue_gas_in"] = self._p_flue_gas_i
        results["T_decarbonized_flue_gas_out"] = self._T_flue_gas_i  # keep same as the inlet flue gas
        results["p_carb_o"] = self._p_amb/(1-self._decarbon_flue_gas_pressure_loss_ratio)  # 压力略高于大气压，需扣减压力损失
        results["p_carb_i"]=self._carbonator_pressure_loss+results["p_carb_o"] 
        results["p_carb"]=(results["p_carb_o"]+results["p_carb_i"])/2
        results["cao_conversion"] = self._cao_conversion
        #results["HTCW"]=self._HTCW       
        #results["HRCP"]=self._HRCP
        results = {**inputs, **results}


        carbonator_results = self.carbonator(inputs,
                                             self._T_carb,
                                             results["p_carb"],
                                             self._cao_conversion)
        results.update(carbonator_results)

        # flue gas fan
        flue_gas_name = self._pw.get_flue_gas_refprop_name()
        flue_gas_pi = self._p_amb
        flue_gas_po = results["p_carb_i"]/(1-self._flue_gas_pressure_loss_ratio)
        flue_gas_mass_rate = results["m_flue_gas_in"]
        flue_gas_fan_results = self.flue_gas_fan_power(self._T_flue_gas_i,
                                                            flue_gas_pi,
                                                            flue_gas_po,
                                                            flue_gas_mass_rate,
                                                            flue_gas_name)
        results.update(flue_gas_fan_results)

        # conveying power
        results["conveying_power"] = self.conveying_power(results["m_cao_in"],results["m_camix_out"])

        # pinch point analysis
        pa = Pinch_point_analyzer(results)
        #print(pa)
        pa_text = pa.write_pyPinch_data_text()
        #print(pa_text)
        hot_util, cold_util,total_HENA = pa.solve(pa_text)
        results["pinch_analysis_text"]=pa_text
        results["total_HEN_area"]=total_HENA    #换热网络总换热面积
        results["hot_utility"] = hot_util #0
        results["cold_utility"] = cold_util

        ## The storage vessels are not insulated, so the residual sensible heat goes dispersed to the environment
        ## avoiding the addition of a dedicated air cooler. (https://doi.org/10.1016/j.ecmx.2020.100039)
        ## cooling power
        ## results["cooling_power"] = self.cooling_power(cold_util)*(-1)

        # energy metrics summary
        results["carb_auxiliary_power"] = results["conveying_power"] + results["flue_gas_fan_power"]
        results["carb_heat_rec_eff"] = results["Q_heat"]/(results["Q_carbonation"]+results["hot_utility"])

        return results


    def flue_gas_fan_power(self, Ti, pi, po, mass_rate, fluid):
        hi = CP.PropsSI('H', 'T', Ti+273.15, 'P', pi, fluid)
        si = CP.PropsSI('S', 'T', Ti+273.15, 'P', pi, fluid)
        ho_s = CP.PropsSI('H', 'P', po, 'S', si, fluid)  #等熵
        ho_c = (ho_s-hi)/self._isentropic_eff_fan+hi
        To = CP.PropsSI('T', 'P', po, 'H', ho_c, fluid)-273.15
        W = ((ho_s-hi)/(self._isentropic_eff_fan*self._mechanical_eff))*mass_rate
        results = {}
        results["p_flue_gas_fan_out"] = po
        results["T_flue_gas_fan_out"] = To
        results["flue_gas_fan_power"] = W
        return results


    def carbonator(self,inputs, Tcarb, pcarb, X):
        T_flue_gas_reactor_in = inputs["T_flue_gas_reactor_in"]
        T_cao_reactor_in = inputs["T_cao_reactor_in"]

        delta_H_Tr = self._mole_reaction_heat(Tcarb, pcarb)  #反应温度下的摩尔反应焓
        
        mass_co2_i = self._vol_rate_flue_gas*self._flue_gas_composition["co2"] *\
            CP.PropsSI('D', 'T', self._T_flue_gas_i+273.15, 'P', self._p_flue_gas_i, "REFPROP::co2")
        mole_co2_i = mass_co2_i/M_CO2
        mole_co2_r = mole_co2_i*self._decarbonized_rate
        mass_co2_r = mole_co2_r*M_CO2

        flue_gas_name = self._pw.get_flue_gas_refprop_name()
        decarbonized_flue_gas_name = self._pw.get_decarbonized_flue_gas_refprop_name()
        mass_flue_gas = self._vol_rate_flue_gas *\
            CP.PropsSI('D', 'T', self._T_flue_gas_i+273.15, 'P', self._p_flue_gas_i, flue_gas_name)
        mass_deconbonized_flue_gas_out = mass_flue_gas - mass_co2_r
        
        mole_cao_in = mole_co2_r/X
        mass_cao_in = mole_cao_in*M_cao
        mole_cao_out = mole_cao_in*(1-X)
        mass_cao_out = mole_cao_out*M_cao
        mole_caco3_out = mole_cao_in*X
        mass_caco3_out = mole_caco3_out*M_caco3
        mass_camix_out=mass_caco3_out+mass_cao_out

        h_Tr_flue_gas = CP.PropsSI('H', 'T', Tcarb+273.15, 'P', pcarb, flue_gas_name) #J/kg
        h_Ti_flue_gas = CP.PropsSI('H', 'T', T_flue_gas_reactor_in+273.15, 'P', pcarb, flue_gas_name)  # 等压过程
        #delta_H_cao = self._pw._cp0mass_cao(Tcarb)*Tcarb - \
                      #self._pw._cp0mass_cao(T_cao_reactor_in)*T_cao_reactor_in # based on mass
        delta_H_cao=1000*(self._pw._h_cao(Tcarb) - self._pw._h_cao(T_cao_reactor_in)) # based on mass
        #反应器理想放热
        Q_carbonation = -(mole_co2_r*delta_H_Tr +              
                          mass_cao_in*delta_H_cao + 
                          mass_flue_gas*(h_Tr_flue_gas - h_Ti_flue_gas))
        #Q_carbonation = -mole_co2_r*delta_H_Tr
        #反应器实际放热
        Q_heat = Q_carbonation*self._carbonator_eff 
        Q_carb_loss = Q_carbonation - Q_heat
        T_amb = self._T_amb+273.15
        T_carb = self._T_carb+273.15
        Ex_Q_heat = Q_heat*(1-T_amb/T_carb)

        E_chem = self._delta_H_Tref*mole_co2_r  #化学能

        H0_caco3 = 29.238  #kj/mol caco3的标准焓
        H0_cao = 123.786  #kj/mol caco3的标准焓
        H0_co2 = 83.772   #kj/mol co2的标准焓 
        H_chem = (H0_cao+H0_co2-H0_caco3)*mole_co2_r*1000   #化学焓
        
        delta_G0_caco3 = -1128.8 #kj/mol caco3的标准生成吉布斯自由能
        E0_ca = 714.003  #kj/mol ca的标准火用
        E0_c = 410.514   #kj/mol C的标准火用
        E0_o = 1.937     #kj/mol O的标准火用
        E0_caco3 = delta_G0_caco3 + E0_ca + E0_c + 3*E0_o  #kj/mol caco3的标准火用
        E0_caco3 = 1.528  #kj/mol caco3的标准火用
        E0_cao = 112.396  #kj/mol cao的标准火用
        E0_co2 = 20.033   #kj/mol co2的标准火用
        Ex_chem_delta = (E0_cao+E0_co2-E0_caco3)*mole_co2_r*1000  #入-出  化学火用
        
        s_Ti_flue_gas = CP.PropsSI('S', 'T', T_flue_gas_reactor_in+273.15, 'P', pcarb, flue_gas_name)
        s_Tr_flue_gas = CP.PropsSI('S', 'T', T_carb, 'P', pcarb, flue_gas_name)
        h_Tamb_flue_gas = CP.PropsSI('H', 'T', T_amb, 'P', pcarb, flue_gas_name)
        s_Tamb_flue_gas = CP.PropsSI('S', 'T', T_amb, 'P', pcarb, flue_gas_name)
        #carb入口flue gas火用
        Ex_flue_gas_in = mass_flue_gas*(h_Ti_flue_gas-h_Tamb_flue_gas-(self._T_amb+273.15)*(s_Ti_flue_gas-s_Tamb_flue_gas))
        #carb中fg火用
        Ex_flue_gas_carb = mass_flue_gas*(h_Tr_flue_gas-h_Tamb_flue_gas-(self._T_amb+273.15)*(s_Tr_flue_gas-s_Tamb_flue_gas))

        ex_cao_in = 1000*(self._pw._h_cao(T_cao_reactor_in) - self._pw._h_cao(self._T_amb)) - \
                     (self._T_amb+273.15)*(self._pw._s_cao(T_cao_reactor_in) - self._pw._s_cao(self._T_amb))
        #carb入口cao火用
        Ex_cao_in = ex_cao_in*mass_cao_in
        #carb中cao火用
        ex_cao_carb = 1000*(self._pw._h_cao(self._T_carb) - self._pw._h_cao(self._T_amb)) - \
                     (self._T_amb+273.15)*(self._pw._s_cao(self._T_carb) - self._pw._s_cao(self._T_amb))
        Ex_cao_carb = ex_cao_carb*mass_cao_in

        ex_cao_carb_out = 1000*(self._pw._h_cao(self._T_carb) - self._pw._h_cao(self._T_amb)) - \
                             (self._T_amb+273.15)*(self._pw._s_cao(self._T_carb) - self._pw._s_cao(self._T_amb))
        ex_caco3_carb_out = 1000*(self._pw._h_caco3(self._T_carb) - self._pw._h_caco3(self._T_amb)) - \
                             (self._T_amb+273.15)*(self._pw._s_caco3(self._T_carb) - self._pw._s_caco3(self._T_amb))
        #carb出口camix火用
        Ex_camix_calciner_out = mass_cao_out*ex_cao_carb_out + mass_caco3_out*ex_caco3_carb_out

        s_To_flue_gas = CP.PropsSI('S', 'T', T_carb, 'P', pcarb, decarbonized_flue_gas_name)
        h_To_flue_gas = CP.PropsSI('H', 'T', T_carb, 'P', pcarb, decarbonized_flue_gas_name)
        h_Tamb_flue_gas_o = CP.PropsSI('H', 'T', T_amb, 'P', pcarb, decarbonized_flue_gas_name)
        s_Tamb_flue_gas_o = CP.PropsSI('S', 'T', T_amb, 'P', pcarb, decarbonized_flue_gas_name)
        #carb出口flue gas火用
        Ex_flue_gas_out = mass_deconbonized_flue_gas_out*\
                          (h_To_flue_gas-h_Tamb_flue_gas_o-(self._T_amb+273.15)*(s_To_flue_gas-s_Tamb_flue_gas_o))

        Ex_delta = Ex_flue_gas_in+Ex_cao_in-Ex_camix_calciner_out-Ex_flue_gas_out   #进出口流动工质的焓㶲差(650℃)
        
        #碳酸化器火用损失
        I_carb = Ex_chem_delta + Ex_delta - Ex_Q_heat


        results = {}
        deconbonized_flue_gas_composition = {}
        deconbonized_flue_gas_composition["co2"] = self._pw._co2_mole_frac_de
        deconbonized_flue_gas_composition["n2"] = self._pw._n2_mole_frac_de
        deconbonized_flue_gas_composition["o2"] = self._pw._o2_mole_frac_de
        results["deconbonized_flue_gas_composition"] = deconbonized_flue_gas_composition
        #results["T_water_reactor_in"]=T_water_reactor_in
        results["mole_cao_in"] = mole_cao_in
        results["m_cao_in"] = mass_cao_in
        results["mole_co2_capture"]=mole_co2_r
        results["m_co2_capture"] = mass_co2_r
        results["m_flue_gas_in"] = mass_flue_gas
        #results["m_water_in"] = mass_water
        results["m_cao_out"] = mass_cao_out
        results["m_caco3_out"] = mass_caco3_out
        results["m_camix_out"] = mass_camix_out
        results["m_deconbonized_flue_gas_out"] = mass_deconbonized_flue_gas_out
        results["T_cao_reactor_in"] = T_cao_reactor_in
        results["delta_H_Tcarb"] = delta_H_Tr
        results["Q_carbonation"] = Q_carbonation
        results["Q_heat"] = Q_heat  #即替代的再热量
        results["Q_carb_loss"] = Q_carb_loss
        results["Ex_Q_heat"] = Ex_Q_heat
        results["E_chem"] = E_chem
        results["H_chem"] = H_chem
        results["Ex_chem_delta"] = Ex_chem_delta
        #results["Ex_flue_gas_in"]=Ex_flue_gas_in
        #results["Ex_cao_in"]=Ex_cao_in
        #results["Ex_camix_calciner_out"]=Ex_camix_calciner_out
        results["Ex_delta"]=Ex_delta
        results["I_carb"]=I_carb

        return results

    def _mole_reaction_heat(self, Tcarb, pcarb):
        Tref = 20
        cp_cao_mean_Tref_Tr = self._pw.cp0mass_mean("cao", Tref, Tcarb)
        cp_caco3_mean_Tref_Tr = self._pw.cp0mass_mean("caco3", Tref, Tcarb)
        h_co2_Tref = CP.PropsSI('H', 'T', Tref+273.15, 'P', pcarb, "REFPROP::co2")
        h_co2_Tr = CP.PropsSI('H', 'T', Tcarb+273.15, 'P', pcarb, "REFPROP::co2")

        #基尔霍夫公式求反应温度下的摩尔反应焓
        delta_H_Tr = self._delta_H_Tref + \
                     (cp_caco3_mean_Tref_Tr*M_caco3 - cp_cao_mean_Tref_Tr*M_cao)*(Tcarb-Tref) - \
                     (h_co2_Tr - h_co2_Tref)*M_CO2
               
        return delta_H_Tr

    def conveying_power(self, m_cao_in,m_camix_o):
        return self._convey_consumption*self._storage_carbonator_distance*(m_cao_in+m_camix_o)
    
    # def cooling_power(self, cold_utility):
    #     return self._cooling_eff*cold_utility


class CalcinerSide(object):
    def __init__(self, parameters) -> None:
        self._pw = Cp0mass_Wrapper(parameters["flue_gas_composition"], 
                                   parameters["decarbonized_rate"])

        self._flue_gas_composition = self._pw._norm_flue_gas_composition_s
        self._decarbonized_rate = parameters["decarbonized_rate"]
        self._cao_conversion = parameters["cao_conversion"]
        self._isentropic_eff_comp = parameters["isentropic_eff_comp"]  #压缩机等熵效率
        self._mechanical_eff = parameters["mechanical_eff"] #机械效率
        self._calciner_eff = parameters["calciner_eff"] #煅烧器效率

        self._convey_consumption = parameters["convey_consumption"]
        self._storage_carbonator_distance = parameters["storage_carbonator_distance"]
        self._p_amb = parameters["p_amb"]
        self._T_amb = parameters["T_amb"]
        self._T_calc = parameters["T_calc"]
        self._T_cooling_co2=parameters["T_cooling_co2"]
        self._p_co2_storage=parameters["p_co2_storage"] 
        self._n_compression=parameters["n_compression"]  #压缩级数
        self._p_calc = self._p_amb
        self._deltaTmin_SSHX = parameters["deltaTmin_SSHX"] #固固最小换热温差
        self._deltaTmin_SGHX = parameters["deltaTmin_SGHX"] #固气最小换热温差
        self._HTC_SSHX = parameters["HTC_SSHX"] 
        self._HTC_SGHX = parameters["HTC_SGHX"] #换热系数
        self._cooling_eff=parameters["cooling_eff"]
        self._delta_H_Tref = 178e3  # J/mole CaO

        make_up_balaner=Make_Up_Flow_Balaner()
        make_up_results=make_up_balaner.solve(self._cao_conversion)
        make_up_ratio=make_up_results["make_up_ratio"]
        if make_up_ratio<0 :
           self._make_up_ratio = 0
        else : 
           self._make_up_ratio = make_up_ratio
        self._make_up_ratio=0
        self._calcination_fraction=make_up_results["calcination_fraction"] #fcalc 1
        self._caco3_mole_fraction_calciner_out=make_up_results["caco3_mole_fraction_calciner_outlet"] #Y 0
    
    def solve(self, mass_camix,mass_caco3_make_up,mfrac):
        results = {}
        calciner_results=self.calciner(mass_camix, mass_caco3_make_up,mfrac)
        results.update(calciner_results)
 
        # CO2 compression
        mass_co2_out=results["mass_co2_out"]
        T_co2_o=results["T_co2_o"]
        compressor_results=self.co2_multiple_stage_compressor(mass_co2_out,
            T_co2_o,self._p_amb,self._p_co2_storage,self._T_cooling_co2,self._n_compression)
        compressor_results["cooling_power"]=self.cooling_power(compressor_results["cooling_energy"])
        results["CO2_compression_train"]=compressor_results

        results["conveying_power"]=self.conveying_power(results["mass_camix_circulated"]+mass_caco3_make_up,results["mass_cao_out"])

        results["calc_auxiliary_power"]=results["conveying_power"]+results["CO2_compression_train"]["cooling_power"]+\
            results["CO2_compression_train"]["compressor_power"]

        return results

    def calciner(self, mass_camix_in, mass_caco3_make_up,mfrac):
        # recirculated inflow mass rate is mass_Camix, in which CaCO3 ocuppied X percentage
        # make_up flow is mass_make_up which is full of fresh CaCO3

        X = self._cao_conversion
        M_camix=X*M_caco3+(1-X)*M_cao
        mole_camix_in=mass_camix_in/M_camix
        mole_camix_circulated = (1-self._make_up_ratio)*mole_camix_in #dispose r Camix for balance
        mass_camix_circulated = mole_camix_circulated*M_camix

        mole_caco3_make_up = mass_caco3_make_up/M_caco3
        mole_caco3_calciner_in = X*mole_camix_circulated + mole_caco3_make_up
        mass_caco3_calciner_in = mole_caco3_calciner_in*M_caco3
        mole_cao_calciner_in = mole_camix_circulated*(1-X)
        mass_cao_calciner_in = mole_cao_calciner_in*M_cao
        mole_calciner_in = mole_camix_circulated+mole_caco3_make_up
        mass_calciner_in = mass_camix_circulated+mass_caco3_make_up
        mole_co2_out = mole_caco3_calciner_in*self._calcination_fraction
        mass_co2_out = mole_co2_out*M_CO2

        mole_caco3_out = mole_camix_in*self._caco3_mole_fraction_calciner_out # 0
        mass_caco3_out = mole_caco3_out*M_caco3 # 0
        mole_cao_out = mole_caco3_calciner_in*self._calcination_fraction+mole_cao_calciner_in
        mass_cao_out = mole_cao_out*M_cao

        mass_camix_out=mass_cao_out+mass_caco3_out  # 100%CaO
        
        #caco3分流
        mole_camix_in_1 = mfrac*mole_calciner_in
        mole_camix_in_2 = (1-mfrac)*mole_calciner_in
        mass_camix_in_1 = mfrac*mass_calciner_in
        mass_camix_in_2 = (1-mfrac)*mass_calciner_in
        self.caco3_mole_fraction_calciner_in=mole_co2_out/mole_cao_out 
        # Hot camix outlet ~ cold camix inlet heat exchanger
        T_camix_i_1, T_camix_o,HXA_cao_camix = self.two_camix_heat_exchanger(mass_camix_in_1, mass_camix_out)
        # Hot CO2 ~ cold ca mixture heat exchanger
        T_camix_i_2, T_co2_o,HXA_co2_camix = self.co2_camix_heat_exchanger(mass_camix_in_2, mass_co2_out)
        Q_HEN_loss = self._pw.cp_camix_mean(self._T_amb, T_camix_o,0)*mass_camix_out*(T_camix_o-self._T_amb) + \
                     mass_co2_out*(CP.PropsSI('H','T',T_co2_o+273.15,'P',self._p_calc,"REFPROP::co2")-\
                                   CP.PropsSI('H','T',self._T_amb+273.15,'P',self._p_calc,"REFPROP::co2"))
        # ca mixture mixer
        T_camix_calc_in = self.caco3_mixer(mass_camix_in_1, T_camix_i_1, mass_camix_in_2, T_camix_i_2)
        # calciner
        delta_H_r_Tcalc = self.reaction_heat()  #反应温度下的摩尔反应焓
        delta_H_cao=1000*(self._pw._h_cao(self._T_calc) - self._pw._h_cao(T_camix_calc_in)) # based on mass 
        delta_H_caco3=1000*(self._pw._h_caco3(self._T_calc) - self._pw._h_caco3(T_camix_calc_in)) # based on mass
        Qe = mole_caco3_calciner_in*delta_H_r_Tcalc+mass_cao_calciner_in*delta_H_cao+mass_caco3_calciner_in*delta_H_caco3
        h_co2_out = CP.PropsSI('H', 'T', self._T_calc+273.15, 'P', self._p_calc, "REFPROP::co2")
        #进出口焓差
        H_delta = 1000*(self._pw._h_cao(T_camix_calc_in)*mass_cao_calciner_in+self._pw._h_caco3(T_camix_calc_in)*mass_caco3_calciner_in)\
                 -(1000*self._pw._h_cao(self._T_calc)*mass_cao_out+1000*self._pw._h_co2(self._T_calc)*mass_co2_out) 
        E_chem = self._delta_H_Tref*mole_caco3_calciner_in
        T_amb = self._T_amb+273.15
        T_calc = self._T_calc+273.15
        Ex_Qcalc = Qe*(1-T_amb/T_calc)   #calc热量火用
        Qe_loss=mole_caco3_make_up*(1-X)*delta_H_r_Tcalc
        We = Qe/self._calciner_eff  
        We_loss=Qe_loss/self._calciner_eff
        E_W_to_Q = We - Qe #电到热的能量损失
        Ex_W_to_Q = We - Ex_Qcalc  # 电到热的㶲损失

        H0_caco3 = 29.238  #kj/mol caco3的标准焓
        H0_cao = 123.786  #kj/mol caco3的标准焓
        H0_co2 = 83.772   #kj/mol co2的标准焓 
        H_chem = (-H0_cao-H0_co2+H0_caco3)*mole_caco3_calciner_in*1000   #入-出 化学焓

        E0_caco3 = 1.528  #kj/mol caco3的标准火用
        E0_cao = 112.396  #kj/mol cao的标准火用
        E0_co2 = 20.033   #kj/mol co2的标准火用
        Ex_caco3 = E0_caco3*mole_caco3_calciner_in*1000
        Ex_cao = E0_cao*mole_caco3_calciner_in*1000
        Ex_co2= E0_co2*mole_caco3_calciner_in*1000
        Ex_chem_delta = -(E0_cao+E0_co2-E0_caco3)*mole_caco3_calciner_in*1000   # 入-出 化学火用

        ex_cao_calciner_in = 1000*(self._pw._h_cao(T_camix_calc_in) - self._pw._h_cao(self._T_amb)) - \
                             (self._T_amb+273.15)*(self._pw._s_cao(T_camix_calc_in) - self._pw._s_cao(self._T_amb))
        ex_caco3_calciner_in = 1000*(self._pw._h_caco3(T_camix_calc_in) - self._pw._h_caco3(self._T_amb)) - \
                             (self._T_amb+273.15)*(self._pw._s_caco3(T_camix_calc_in) - self._pw._s_caco3(self._T_amb))
        ex_cao_calciner = 1000*(self._pw._h_cao(self._T_calc) - self._pw._h_cao(self._T_amb)) - \
                         (self._T_amb+273.15)*(self._pw._s_cao(self._T_calc) - self._pw._s_cao(self._T_amb))
        ex_caco3_calciner = 1000*(self._pw._h_caco3(self._T_calc) - self._pw._h_caco3(self._T_amb)) - \
                           (self._T_amb+273.15)*(self._pw._s_caco3(T_camix_calc_in) - self._pw._s_caco3(self._T_amb))
        
        #进入calc前camix火用:
        Ex_camix_calciner_in = mass_cao_calciner_in*ex_cao_calciner_in + mass_caco3_calciner_in*ex_caco3_calciner_in 
        #反应温度camix火用：
        Ex_camix_calciner = mass_cao_calciner_in*ex_cao_calciner + mass_caco3_calciner_in*ex_caco3_calciner

        h_co2_out = CP.PropsSI('H', 'T', T_calc, 'P', self._p_calc, "REFPROP::co2")
        h_co2_HEN_out = CP.PropsSI('H', 'T', T_co2_o+273.15, 'P', self._p_calc, "REFPROP::co2")
        h_co2_amb = CP.PropsSI('H', 'T', T_amb, 'P', self._p_amb, "REFPROP::co2")
        s_co2_out = CP.PropsSI('S', 'T', T_calc, 'P', self._p_calc, "REFPROP::co2")
        s_co2_HEN_out = CP.PropsSI('S', 'T', T_co2_o+273.15, 'P', self._p_calc, "REFPROP::co2")
        s_co2_amb = CP.PropsSI('S', 'T', T_amb, 'P', self._p_amb, "REFPROP::co2")
        #calc出口900 ℃ co2火用:
        Ex_co2_out = mass_co2_out*(h_co2_out-h_co2_amb)-mass_co2_out*(self._T_amb+273.15)*(s_co2_out-s_co2_amb)

        ex_cao_out = 1000*(self._pw._h_cao(self._T_calc) - self._pw._h_cao(self._T_amb)) - \
                     (self._T_amb+273.15)*(self._pw._s_cao(self._T_calc) - self._pw._s_cao(self._T_amb))
        #calc出口900 ℃ cao火用:
        Ex_cao_out = ex_cao_out*mass_cao_out

        Ex_H_delta = -(Ex_co2_out+Ex_cao_out-Ex_camix_calciner_in)  #calc进出口流动工质的焓㶲差

        ex_cao_HEN_out = 1000*(self._pw._h_cao(T_camix_o) - self._pw._h_cao(self._T_amb)) - \
                     (self._T_amb+273.15)*(self._pw._s_cao(T_camix_o) - self._pw._s_cao(self._T_amb))
        Ex_cao_HEN_out = ex_cao_HEN_out*mass_cao_out
        Ex_co2_HEN_out = mass_co2_out*(h_co2_HEN_out-h_co2_amb)-mass_co2_out*(self._T_amb+273.15)*(s_co2_HEN_out-s_co2_amb)
        Ex_HEN_loss = (Ex_co2_out+Ex_cao_out) - (Ex_camix_calciner_in+Ex_cao_HEN_out+Ex_co2_HEN_out)
        
        #煅烧器能量损失
        #L_calc = We + H_delta + H_chem_delta
        #煅烧器火用损失
        I_calc = We + Ex_H_delta + Ex_chem_delta

        results = {}
        results["T_calc"]=self._T_calc
        results["p_calc"]=self._p_amb
        results["mfrac"]=mfrac
        results["calcination_fraction"]=self._calcination_fraction
        results["caco3_mole_fraction_calciner_inlet"]=self.caco3_mole_fraction_calciner_in
        results["caco3_mole_fraction_calciner_outlet"]=self._caco3_mole_fraction_calciner_out

        results["mole_camix_in"]=mole_camix_in
        results["mole_camix_circulated"]=mole_camix_circulated
        results["mole_caco3_make_up"]=mole_caco3_make_up
        results["mole_caco3_calciner_in"]=mole_caco3_calciner_in
        results["mole_cao_calciner_in"]=mole_cao_calciner_in
        results["mole_camix_calciner_in"]=mole_calciner_in
        results["mole_cao_out"]=mole_cao_out
        results["mole_co2_out"]=mole_co2_out

        results["mass_camix_in"]=mass_camix_in
        results["mass_camix_circulated"]=mass_camix_circulated
        results["mass_caco3_make_up"]=mass_caco3_make_up
        results["mass_caco3_calciner_in"]=mass_caco3_calciner_in
        results["mass_cao_calciner_in"]=mass_cao_calciner_in
        results["mass_camix_calciner_in"]=mass_calciner_in
        results["mass_cao_out"]=mass_cao_out
        results["mass_co2_out"]=mass_co2_out
        results["mass_caco3_out"]=mass_caco3_out

        results["mole_calcination"]=mole_co2_out
        results["mole_camix_in_1"]=mole_camix_in_1
        results["mole_camix_in_2"]=mole_camix_in_2
        results["mass_camix_in_1"]=mass_camix_in_1
        results["mass_camix_in_2"]=mass_camix_in_2

        results["T_camix_o"] = T_camix_o
        results["T_co2_o"] = T_co2_o
        results["T_camix_i_1"] = T_camix_i_1
        results["T_camix_i_2"] = T_camix_i_2
        results["T_camix_reactor_in"] = T_camix_calc_in
        results["delta_H_Tcalc"] = delta_H_r_Tcalc
        results["Qe_calc"] = Qe
        results["Ex_Qcalc"] = Ex_Qcalc
        results["We_calc"] = We
        results["Qe_calc_loss"] = Qe_loss
        results["We_calc_loss"] = We_loss
        results["HEN_area_cao_camix"]=HXA_cao_camix
        results["HEN_area_co2_camix"]=HXA_co2_camix
        results["total_HEN_area"]=HXA_cao_camix+HXA_co2_camix
        results["Q_HEN_loss"]=Q_HEN_loss
        results["Ex_HEN_loss"]=Ex_HEN_loss
        results["E_W_to_Q"] = E_W_to_Q    #电到热的能损失
        results["Ex_W_to_Q"] = Ex_W_to_Q  #电到热的㶲损失
        results["E_chem"] = E_chem          #化学能  
        results["H_chem"] = H_chem
        results["Ex_chem"] = Ex_chem_delta   #化学用
        results["H_delta"] = H_delta
        results["Ex_H_delta"] = Ex_H_delta
        #results["Ex_camix_delta"] = Ex_camix_delta
        #results["L_calc"] = L_calc
        results["I_calc"] = I_calc

        return results

    def reaction_heat(self):
        Tref = self._T_amb
        Tcalc = self._T_calc
        pcalc = self._p_calc
        cp_caco3_mean = self._pw.cp0mass_mean("caco3", Tref, Tcalc)
        cp_cao_mean = self._pw.cp0mass_mean("cao", Tref, Tcalc)
        M_cao = 56e-3  # kg/mol
        M_caco3 = 100e-3  # kg/mol
        M_CO2 = 44e-3  # kg/mol

        # q1=(cp_cao_mean*M_cao-cp_caco3_mean*M_caco3)*(Tcalc-Tref)
        # q2=(CP.PropsSI('H', 'T', Tcalc+273.15, 'P', pcalc, "REFPROP::co2") -
        #       CP.PropsSI('H', 'T', Tref+273.15, 'P', pcalc, "REFPROP::co2"))*M_CO2
        # delta_H_Tr=self._delta_H_Tref+q1+q2
        delta_H_Tr = self._delta_H_Tref+(cp_cao_mean*M_cao-cp_caco3_mean*M_caco3)*(Tcalc-Tref)\
            + (CP.PropsSI('H', 'T', Tcalc+273.15, 'P', pcalc, "REFPROP::co2") -
                CP.PropsSI('H', 'T', Tref+273.15, 'P', pcalc, "REFPROP::co2"))*M_CO2
        return delta_H_Tr
    
    def two_camix_heat_exchanger(self, m_camix_i, m_camix_o):
        T_camix_i_hi = self._T_amb
        T_camix_o_hi = self._T_calc
        cp_camix_o_mean_Tamb_Tr = self._pw.cp_camix_mean(T_camix_i_hi, T_camix_o_hi,self._caco3_mole_fraction_calciner_out)
        cp_camix_i_mean_Tamb_Tr = self._pw.cp_camix_mean(T_camix_i_hi, T_camix_o_hi, self.caco3_mole_fraction_calciner_in)
        deltaTmin = self._deltaTmin_SSHX
        results= self.SS_heat_exchanger(m_camix_i, cp_camix_i_mean_Tamb_Tr, m_camix_o, 
            cp_camix_o_mean_Tamb_Tr,T_camix_i_hi, T_camix_o_hi, deltaTmin)
        T_camix_i_ho_n_1=results["Toc"]
        T_camix_o_ho_n_1=results["Toh"]
        T_camix_i_ho_n = 0
        T_camix_o_ho_n = 0
        eps = 2

        while abs(T_camix_i_ho_n_1-T_camix_i_ho_n) > eps or abs(T_camix_o_ho_n_1-T_camix_o_ho_n) > eps:
            T_camix_i_ho_n = T_camix_i_ho_n_1
            T_camix_o_ho_n = T_camix_o_ho_n_1
            cp_camix_i_mean = self._pw.cp_camix_mean(T_camix_i_hi, T_camix_i_ho_n, self.caco3_mole_fraction_calciner_in)
            cp_camix_o_mean = self._pw.cp_camix_mean(T_camix_o_hi, T_camix_o_ho_n,self._caco3_mole_fraction_calciner_out)
            results = self.SS_heat_exchanger(m_camix_i, cp_camix_i_mean, m_camix_o, cp_camix_o_mean,
                T_camix_i_hi, T_camix_o_hi, deltaTmin)
            T_camix_i_ho_n_1=results["Toc"]
            T_camix_o_ho_n_1=results["Toh"]
        HXA=results["HXA"]
        return T_camix_i_ho_n_1, T_camix_o_ho_n_1,HXA

    def SS_heat_exchanger(self, mc, cpc, mh, cph, Tic, Tih, deltaTmin):
        if mc*cpc > mh*cph:
            Toh = Tic+deltaTmin
            Toc = mh*cph*(Tih-Toh)/(mc*cpc)+Tic
        else:
            Toc = Tih-deltaTmin
            Toh = Tih-mc*cpc*(Toc-Tic)/(mh*cph)
        Q=mc*cpc*(Toc-Tic)
        deltaT1=(Tih-Toc)/2
        deltaT2=(Toh-Tic)/2
        lmtd=(deltaT1-deltaT2)/(math.log(deltaT1)-math.log(deltaT2))
        HXA=Q/(self._HTC_SSHX*lmtd)
        results={}
        results["Toc"]=Toc
        results["Toh"]=Toh
        results["Q"]=Q
        results["LMTD"]=lmtd
        results["HXA"]=HXA
        return results

    def co2_camix_heat_exchanger(self, m_camin, m_co2):
        T_camix_in = self._T_amb
        T_co2_in = self._T_calc
        cp_camix_mean_Tamb_Tr = self._pw.cp_camix_mean(T_camix_in, T_co2_in, self.caco3_mole_fraction_calciner_in)
        deltaTmin = self._deltaTmin_SGHX
        results = self.SG_heat_exchanger(m_camin, cp_camix_mean_Tamb_Tr, m_co2,
                        T_camix_in, T_co2_in, self._p_calc, deltaTmin)
        T_camix_out_n_1=results["Toc"]
        T_co2_out_n_1=results["Toh"]

        T_camix_out_n = 0
        T_co2_out_n = 0
        eps = 1.5

        while abs(T_camix_out_n_1-T_camix_out_n) > eps or abs(T_co2_out_n_1-T_co2_out_n) > eps:
            T_camix_out_n = T_camix_out_n_1
            T_co2_out_n = T_co2_out_n_1
            cp_camix_mean = self._pw.cp_camix_mean(T_camix_in, T_camix_out_n, self.caco3_mole_fraction_calciner_in)
            results = self.SG_heat_exchanger(m_camin, cp_camix_mean, m_co2,
                              T_camix_in, T_co2_in, self._p_calc, deltaTmin)
            T_camix_out_n_1=results["Toc"]
            T_co2_out_n_1=results["Toh"]
        HXA=results["HXA"]
        return T_camix_out_n_1, T_co2_out_n_1,HXA

    def SG_heat_exchanger(self, mc, cpc, mh, Tic, Tih, pcalc, deltaTmin):
        # Hot fluid is Gas  CO2:
        Toh = Tic+deltaTmin
        Qh = mh*(CP.PropsSI('H', 'T', Tih+273.15, 'P', pcalc, "REFPROP::co2") -
                 CP.PropsSI('H', 'T', Toh+273.15, 'P', pcalc, "REFPROP::co2"))
        cph = Qh/(mh*(Tih-Toh))
        if mc*cpc > mh*cph:
            Toc = Qh/(mc*cpc)+Tic
        else:
            Toc = Tih-deltaTmin
            Qc = mc*cpc*(Toc-Tic)
            Hhi = mh*CP.PropsSI('H', 'T', Tih+273.15, 'P', pcalc, "REFPROP::co2")
            Hho = Hhi-Qc
            hhmo = Hho/mh
            Toh = CP.PropsSI('T', 'H', hhmo, 'P', pcalc, "REFPROP::co2")-273.15
            cph = Qc/(mh*(Tih-Toh))
            if mc*cpc > mh*cph:
                raise Exception("some error happen in SG_heat_exchanger")
        
        Q=mc*cpc*(Toc-Tic)
        deltaT1=Tih-Toc
        deltaT2=Toh-Tic
        lmtd=(deltaT1-deltaT2)/(math.log(deltaT1)-math.log(deltaT2))
        HXA=Q/(self._HTC_SGHX*lmtd)
        results={}
        results["Toc"]=Toc
        results["Toh"]=Toh
        results["Q"]=Q
        results["LMTD"]=lmtd
        results["HXA"]=HXA
        return results

    def caco3_mixer(self, m1, T1, m2, T2):
        Ton = 0
        Ton_1 = (m1*T1+m2*T2)/(m1+m2)
        eps = 1
        while abs(Ton_1-Ton) < eps:
            Ton = Ton_1
            cp1 = self._pw.cp_camix_mean(T1, Ton_1, self.caco3_mole_fraction_calciner_in)
            cp2 = self._pw.cp_camix_mean(T2, Ton_1, self.caco3_mole_fraction_calciner_in)
            Ton_1 = (m1*cp1*T1+m2*cp2*T2)/(m1*cp1+m2*cp2)
        return Ton_1

    def co2_multiple_stage_compressor(self,m,Ti,pi,po,Tc,n):
        pr=pow(po/pi,1./n) #压缩比
        i=1
        pis=[]
        pos=[]
        Ws=[]
        Tos=[]
        Qcs=[]
        pi_i=pi
        Ti_i=Ti
        while i<=n:
            po_i=pi_i*pr
            To_i,W_i=self.compressor_power(m,Ti_i, pi_i, po_i, "REFPROP::co2")
            hi_Ti= CP.PropsSI('H', 'T', To_i+273.15, 'P', po_i, "REFPROP::co2")
            hi_Tc = CP.PropsSI('H', 'T', Tc+273.15, 'P', po_i, "REFPROP::co2")
            Qc=m*(hi_Ti-hi_Tc)
            pis.append(pi_i)
            pos.append(po_i)
            Ws.append(W_i)
            Tos.append(To_i)
            Qcs.append(Qc)
            i=i+1
            Ti_i=Tc
            pi_i=po_i
        Wt=np.sum(Ws)
        Qct=np.sum(Qcs)
        results={}
        results["compressor_Ti"]=Ti
        results["compressor_To_stages"]=Tos
        results["compressor_Tc"]=Tc
        results["compressor_pi_stages"]=pis
        results["compressor_po_stages"]=pos
        results["compressor_power_stages"]=Ws
        results["compressor_cooling_energy_stages"]=Qcs
        results["compressor_power"]=Wt
        results["cooling_energy"]=Qct
        return results

    def compressor_power(self, mass_rate,Ti, pi, po, fluid):
        hi = CP.PropsSI('H', 'T', Ti+273.15, 'P', pi, fluid)
        si = CP.PropsSI('S', 'T', Ti+273.15, 'P', pi, fluid)
        ho_s = CP.PropsSI('H', 'P', po, 'S', si, fluid)
        ho_c = (ho_s-hi)/self._isentropic_eff_comp+hi
        To = CP.PropsSI('T', 'P', po, 'H', ho_c, fluid)-273.15
        W = ((ho_c-hi)/self._mechanical_eff)*mass_rate
        return To,W

    def conveying_power(self, m_camix_i,m_cao_o):
        return self._convey_consumption*self._storage_carbonator_distance * \
            (m_camix_i+m_cao_o)
    
    def cooling_power(self, cold_utility):
        return self._cooling_eff*cold_utility




