from pathlib import Path  
import sys
CaLRepo = Path.cwd().parent.parent.parent
#print(CaLRepo)
sys.path.append(f"{CaLRepo}/utilities/")

import math
import numpy as np
import CoolProp.CoolProp as CP

from Cp0massWrapper import Cp0mass_Wrapper
from pyMakeUpFlowBalaner import Make_Up_Flow_Balaner
from pyPinchPointAnalyzer import Pinch_point_analyzer_carb,Pinch_point_analyzer_calc

M_cao = 56e-3  # kg/mol
M_caco3 = 100e-3  # kg/mol
M_CO2 = 44e-3  # kg/mol
M_H2 = 2e-3  # kg/mol
M_CO = 28e-3  # kg/mol
M_H2O = 18e-3  # kg/mol
M_CH4 = 16e-3  # kg/mol
rho_CaCO3=2710 # kg/m3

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

        self._carbonator_eff = parameters["carbonator_eff"]  #碳酸化器效率
        self._convey_consumption = parameters["convey_consumption"]
        self._storage_carbonator_distance = parameters["storage_carbonator_distance"]
        self._cooling_eff = parameters["cooling_eff "] #
        self._delta_T_pinch = parameters["delta_T_pinch"]
        self._p_amb = parameters["p_amb"]  #环境压力
        self._T_amb = parameters["T_amb"]  #环境温度
        self._p_flue_gas_i = self._p_amb
        self._delta_H_Tref_CaO = -178e3  # J/mole CaO 标准摩尔焓
        self._delta_H_Tref_RWGS = 41.2e3  # J/mole H2+CO2→H2O+CO 标准摩尔焓
        self._delta_h = 3178.6*1000  # J/kg CaO

    def solve(self, inputs):
        results = {}
        results["cao_conversion"] = inputs["cao_conversion"]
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

        carbonator_results = self.carbonator(self._T_carb,
                                             results["p_carb"],
                                             inputs["cao_conversion"])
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
        pa = Pinch_point_analyzer_carb(results)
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

    def carbonator(self, Tcarb, pcarb, X):
        T_flue_gas_reactor_in = self._T_carb - self._delta_T_pinch
        T_cao_reactor_in = self._T_carb - self._delta_T_pinch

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

        E_chem = self._delta_H_Tref_CaO*mole_co2_r  #化学能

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
        results["T_flue_gas_reactor_in"] = T_flue_gas_reactor_in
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
        results["Ex_HEN_delta"]=Ex_delta
        results["I_carb"]=I_carb

        return results

    def _mole_reaction_heat(self, Tcarb, pcarb):
        Tref = 20
        cp_cao_mean_Tref_Tr = self._pw.cp0mass_mean("cao", Tref, Tcarb)
        cp_caco3_mean_Tref_Tr = self._pw.cp0mass_mean("caco3", Tref, Tcarb)
        h_co2_Tref = CP.PropsSI('H', 'T', Tref+273.15, 'P', pcarb, "REFPROP::co2")
        h_co2_Tr = CP.PropsSI('H', 'T', Tcarb+273.15, 'P', pcarb, "REFPROP::co2")

        #基尔霍夫公式求反应温度下的摩尔反应焓
        delta_H_Tr = self._delta_H_Tref_CaO + \
                     (cp_caco3_mean_Tref_Tr*M_caco3 - cp_cao_mean_Tref_Tr*M_cao)*(Tcarb-Tref) - \
                     (h_co2_Tr - h_co2_Tref)*M_CO2
               
        return delta_H_Tr

    def conveying_power(self, m_cao_in,m_camix_o):
        return self._convey_consumption*self._storage_carbonator_distance*(m_cao_in+m_camix_o)
    
    def cooling_power(self, cold_utility):
        return self._cooling_eff*cold_utility


class CalcinerSide(object):
    def __init__(self, parameters) :        
        self._pw = Cp0mass_Wrapper(parameters["flue_gas_composition"], 
                                   parameters["decarbonized_rate"])

        self._flue_gas_composition = self._pw._norm_flue_gas_composition_s
        self._decarbonized_rate = parameters["decarbonized_rate"]
        #self._isentropic_eff_comp = parameters["isentropic_eff_comp"]  #压缩机等熵效率
        self._isentropic_eff_fan_CH4 = parameters["isentropic_eff_fan"]
        self._mechanical_eff = parameters["mechanical_eff"] #机械效率
        self._calciner_eff = parameters["calciner_eff"] #煅烧器效率
        self._CH4_pressure_loss_ratio = parameters["CH4_pressure_loss_ratio"]  #CH4压力损失率
        self._CH4_out_pressure_loss_ratio = parameters["CH4_out_pressure_loss_ratio"] #合成气压力损失率
        self._calc_pressure_loss=parameters["calciner_pressure_loss"] #碳酸化器压力损失

        self._convey_consumption = parameters["convey_consumption"]
        self._storage_carbonator_distance = parameters["storage_carbonator_distance"]
        self._p_amb = parameters["p_amb"]
        self._T_amb = parameters["T_amb"]
        self._T_calc = parameters["T_calc"]
        self._delta_T_pinch = parameters["delta_T_pinch"] #最小换热温差
        self._cooling_eff=parameters["cooling_eff"]
        self._delta_H_Tref_CaO = 178e3  # J/mole CaO
        self._delta_H_Tref_CH4 = 247e3 # J/mole  CO2 + CH4 → 2CO + 2H2
        self._delta_H_Tref = self._delta_H_Tref_CaO + self._delta_H_Tref_CH4    # CaCO3 + CH4 → CaO + 2CO + 2H2
        self._T_CH4_in = parameters["T_CH4_in"]
        self._p_CH4_in = self._p_amb
        self._calciner_capacity_factor = parameters["calciner_capacity_factor"]
        self._CaCO3_storage_duration_hours = parameters["CaCO3_storage_duration_hours"]

    def solve(self, inputs):
        results={}
        self._cao_conversion = inputs["cao_conversion"]
        results["cao_conversion"] = inputs["cao_conversion"]
        results["flue_gas_composition"] = self._flue_gas_composition
        results["deconbonized_rate"] = self._decarbonized_rate
        results["T_calc"] = self._T_calc
        results["p_amb"] = self._p_amb
        results["T_amb"] = self._T_amb
        results["delta_T_pinch"] = self._delta_T_pinch
        results["T_CH4_in"] = self._T_CH4_in
        results["p_CH4_in"] = self._p_CH4_in
        results["T_H2_out"] = self._T_CH4_in  # keep same as the inlet CH4
        results["T_CO_out"] = self._T_CH4_in  # keep same as the inlet CH4
        results["p_calc_o"] = self._p_amb/(1-self._CH4_out_pressure_loss_ratio)  # 压力略高于大气压，需扣减压力损失
        results["p_calc_i"]=self._calc_pressure_loss+results["p_calc_o"] 
        results["p_calc"]=(results["p_calc_o"]+results["p_calc_i"])/2

        make_up_balaner=Make_Up_Flow_Balaner()
        make_up_results=make_up_balaner.solve(self._cao_conversion)
        make_up_ratio=make_up_results["make_up_ratio"]
        if make_up_ratio<0 :
           self._make_up_ratio = 0
        else : 
           self._make_up_ratio = make_up_ratio
        results["make_up_ratio"] = self._make_up_ratio
        #self._make_up_ratio=0
        self._calcination_fraction=make_up_results["calcination_fraction"] #fcalc 1
        self._caco3_mole_fraction_calciner_out=make_up_results["caco3_mole_fraction_calciner_outlet"] #Y 0\

        M_camix=self._cao_conversion*M_caco3+(1-self._cao_conversion)*M_cao
        mole_camix=inputs["mass_camix"]/M_camix
        self._mass_caco3_make_up=mole_camix*self._make_up_ratio*M_caco3

        calciner_results=self.calciner(inputs, results["p_calc"])
        results.update(calciner_results)

        results["conveying_power"]=\
          self.conveying_power(results["mass_camix_circulated"]+self._mass_caco3_make_up,results["mass_cao_out"])
        
        CH4_fan_pi = self._p_amb
        CH4_fan_po = results["p_calc_i"]/(1-self._CH4_pressure_loss_ratio)
        m_CH4 = results["mole_CH4_in"]*M_CH4
        
        CH4_fan_results = self.CH4_fan_power(self._T_CH4_in, CH4_fan_pi, CH4_fan_po, m_CH4 )
        results.update(CH4_fan_results)
        # pinch point analysis
        pa = Pinch_point_analyzer_calc(results)
        #print(pa)
        pa_text = pa.write_pyPinch_data_text()
        #print(pa_text)
        hot_util, cold_util,total_HENA = pa.solve(pa_text)
        results["pinch_analysis_text"]=pa_text
        results["total_HEN_area"]=total_HENA    #换热网络总换热面积
        results["hot_utility"] = hot_util 
        results["cold_utility"] = cold_util

        results["calc_auxiliary_power"] = results["conveying_power"] + results["CH4_fan_power"]
        #results["eff_calcside"] = results["E_chem"]/(results["We_calc"]+results["calc_auxiliary_power"]+results["cold_utility"]*self._cooling_eff)

        # post process
        results["calciner_capacity_factor"]=self._calciner_capacity_factor
        results["CaCO3_storage_duration_hours"]=self._CaCO3_storage_duration_hours
        results["make-up_limestone_percentage"]=self._make_up_ratio
        mole_Ca_initial_storage=results["mole_cao_out"]*3600*self._CaCO3_storage_duration_hours
        results["CaCO3_storage_mass_circulated"]=mole_Ca_initial_storage*(1-self._make_up_ratio)*M_caco3
        results["CaCO3_storage_volume_circulated"]=results["CaCO3_storage_mass_circulated"]/rho_CaCO3
        results["CaCO3_storage_mass_make_up"]=mole_Ca_initial_storage*self._make_up_ratio*M_caco3
        results["CaCO3_storage_volume_make_up"]=results["CaCO3_storage_mass_make_up"]/rho_CaCO3

        return results

    def calciner(self, inputs, p_calc):
        # recirculated inflow mass rate is mass_Camix, in which CaCO3 ocuppied X percentage
        # make_up flow is mass_make_up which is full of fresh CaCO3
        T_camix_calc_in = self._T_calc-self._delta_T_pinch
        T_CH4_calc_in = self._T_calc-self._delta_T_pinch
        mass_camix_in = inputs["mass_camix"]
        mass_caco3_make_up = self._mass_caco3_make_up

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
        mole_camix_calciner_in = mole_camix_circulated+mole_caco3_make_up
        mass_camix_calciner_in = mass_camix_circulated+mass_caco3_make_up
        mole_CH4_in = mole_caco3_calciner_in
        mass_CH4_in = mole_CH4_in*M_CH4

        mole_co_out = 2*mole_caco3_calciner_in*self._calcination_fraction
        mass_co_out = mole_co_out*M_CO
        mole_H2_out = 2*mole_caco3_calciner_in*self._calcination_fraction
        mass_H2_out = mole_H2_out*M_H2
        mole_caco3_out = mole_camix_in*self._caco3_mole_fraction_calciner_out # 0
        mass_caco3_out = mole_caco3_out*M_caco3 # 0
        mole_cao_out = mole_caco3_calciner_in*self._calcination_fraction+mole_cao_calciner_in
        mass_cao_out = mole_cao_out*M_cao
        mass_camix_out=mass_cao_out+mass_caco3_out  # 100%CaO

        calc_out_gas_name = self._pw.get_calc_out_gas_refprop_name(mole_H2_out,mole_co_out)

        self.caco3_mole_fraction_calciner_in=mole_caco3_calciner_in/mole_camix_calciner_in

        # calciner
        delta_H_r_Tcalc = self.reaction_heat(self._T_calc,p_calc)  #反应温度下的摩尔反应焓   CaCO3 + H2 → CaO + CO + H2O
        delta_H_r_Tcalc_CaCO3 = self.reaction_heat_CaCO3(self._T_calc,p_calc)  #反应温度下的摩尔反应焓   CaCO3  → CaO + CO2
        delta_H_cao=1000*(self._pw._h_cao(self._T_calc) - self._pw._h_cao(T_camix_calc_in)) # based on mass 
        delta_H_caco3=1000*(self._pw._h_caco3(self._T_calc) - self._pw._h_caco3(T_camix_calc_in)) # based on mass
        delta_H_CH4=CP.PropsSI('H', 'T', self._T_calc+273.15, 'P', p_calc, "methane") - \
                    CP.PropsSI('H', 'T', T_CH4_calc_in+273.15, 'P', p_calc, "methane")
        #煅烧器能量需求  反应热+预热
        Qe = mole_caco3_calciner_in*delta_H_r_Tcalc+\
             mass_cao_calciner_in*delta_H_cao+mass_caco3_calciner_in*delta_H_caco3+mass_CH4_in*delta_H_CH4
        Qe_CaCO3 = mole_caco3_calciner_in*delta_H_r_Tcalc_CaCO3+\
                   mass_cao_calciner_in*delta_H_cao+mass_caco3_calciner_in*delta_H_caco3+mass_CH4_in*delta_H_CH4
        #进出口焓差
        H_delta = 1000*(self._pw._h_cao(T_camix_calc_in)*mass_cao_calciner_in\
                 +self._pw._h_caco3(T_camix_calc_in)*mass_caco3_calciner_in+self._pw._h_ch4(T_CH4_calc_in)*mass_CH4_in)\
                 -1000*(self._pw._h_cao(self._T_calc)*mass_cao_out+self._pw._h_co(self._T_calc)*mass_co_out \
                 +self._pw._h_h2(self._T_calc)*mass_H2_out) 
        #化学能 
        E_chem = self._delta_H_Tref*mole_caco3_calciner_in
        
        T_amb = self._T_amb+273.15
        T_calc = self._T_calc+273.15
        Ex_Qcalc = Qe*(1-T_amb/T_calc)   #calc热量火用
        We = Qe/self._calciner_eff
        We_CaCO3 = Qe_CaCO3/self._calciner_eff
        E_W_to_Q = We - Qe #电到热的能量损失
        Ex_W_to_Q = We - Ex_Qcalc  # 电到热的㶲损失
        Q_HEN_loss = We - E_W_to_Q - E_chem

        H0_caco3 = 29.238  #kj/mol caco3的标准焓
        H0_cao = 123.786  #kj/mol caco3的标准焓
        H0_co2 = 83.772   #kj/mol co2的标准焓 
        H0_co = 334.259  
        H0_h2o = 64.871
        H0_H2 = 274.158
        H0_CH4 = 885.962
        delta_Hf_caco3 = -1207.6  #kj/mol caco3的标准生成焓
        delta_Hf_cao = -635.090  
        delta_Hf_co2 = -393.509  
        delta_Hf_co = -110.525  
        delta_Hf_h2o = -285.83
        delta_Hf_H2 = 0
        delta_Hf_CH4 = -74.81
        delta_H_co = 282.984  #kj/mol CO热值
        delta_H_H2 = 285.83  
        delta_H_CH4 = 890.359 
        En_chem_CH4 =  delta_H_CH4*mole_caco3_calciner_in*1000
        En_chem_H2 = 2*delta_H_H2*mole_caco3_calciner_in*1000
        En_chem_CO = 2*delta_H_co*mole_caco3_calciner_in*1000
        H_chem = (-delta_Hf_cao-delta_Hf_co2+delta_Hf_caco3)*mole_caco3_calciner_in*1000   #入-出 化学焓 =E_chem
        H_chem = (-delta_Hf_cao-2*delta_Hf_co-2*delta_Hf_H2+delta_Hf_caco3+delta_Hf_CH4)*mole_caco3_calciner_in*1000   #入-出 化学焓 =E_chem 

        E0_caco3 = 1.528  #kj/mol caco3的标准火用
        E0_cao = 112.396  #kj/mol cao的标准火用
        E0_co2 = 20.033   #kj/mol co2的标准火用
        E0_co = 275.315
        E0_h2o = 8.577
        E0_H2 = 235.189
        E0_CH4 = 830.426
        delta_E0_caco3 = -1128.79  #kj/mol caco3的标准火用
        delta_E0_cao = -604.03  #kj/mol cao的标准火用
        delta_E0_co2 = -394.359   #kj/mol co2的标准火用
        delta_E0_co = -137.168
        delta_E0_h2o = -237.129
        delta_E0_H2 = 0
        delta_E0_CH4 = -50.72
        Ex_chem_CH4 = E0_CH4*mole_caco3_calciner_in*1000
        Ex_chem_H2 = 2*E0_H2*mole_caco3_calciner_in*1000
        Ex_chem_CO = 2*E0_co*mole_caco3_calciner_in*1000
        Ex_chem_delta_1 = (E0_cao+E0_co2-E0_caco3)*mole_caco3_calciner_in*1000   # 入-出 化学火用 化学反应㶲
        #Ex_chem_delta = -(E0_cao+2*E0_co+2*E0_H2-E0_caco3-E0_CH4)*mole_caco3_calciner_in*1000   # 入-出 化学火用 化学反应㶲
        Ex_chem_delta = -(Ex_chem_H2+Ex_chem_CO-Ex_chem_CH4+Ex_chem_delta_1)

        ex_cao_calc_in = 1000*(self._pw._h_cao(T_camix_calc_in) - self._pw._h_cao(self._T_amb)) - \
                             (self._T_amb+273.15)*(self._pw._s_cao(T_camix_calc_in) - self._pw._s_cao(self._T_amb))
        ex_caco3_calc_in = 1000*(self._pw._h_caco3(T_camix_calc_in) - self._pw._h_caco3(self._T_amb)) - \
                             (self._T_amb+273.15)*(self._pw._s_caco3(T_camix_calc_in) - self._pw._s_caco3(self._T_amb))
        ex_cao_calc = 1000*(self._pw._h_cao(self._T_calc) - self._pw._h_cao(self._T_amb)) - \
                         (self._T_amb+273.15)*(self._pw._s_cao(self._T_calc) - self._pw._s_cao(self._T_amb))
        ex_caco3_calc = 1000*(self._pw._h_caco3(self._T_calc) - self._pw._h_caco3(self._T_amb)) - \
                           (self._T_amb+273.15)*(self._pw._s_caco3(T_camix_calc_in) - self._pw._s_caco3(self._T_amb))
        h_CH4_calc_in = CP.PropsSI('H', 'T', T_CH4_calc_in+273.15, 'P', p_calc, "methane")
        s_CH4_calc_in = CP.PropsSI('S', 'T', T_CH4_calc_in+273.15, 'P', p_calc, "methane")
        h_CH4_amb = CP.PropsSI('H', 'T', T_amb, 'P', self._p_amb, "methane")
        s_CH4_amb = CP.PropsSI('S', 'T', T_amb, 'P', self._p_amb, "methane")
        h_H2_calc_out = CP.PropsSI('H', 'T', T_calc, 'P', p_calc, "hydrogen")
        s_H2_calc_out = CP.PropsSI('S', 'T',T_calc, 'P', p_calc, "hydrogen")
        h_H2_amb = CP.PropsSI('H', 'T', T_amb, 'P', self._p_amb, "hydrogen")
        s_H2_amb = CP.PropsSI('S', 'T', T_amb, 'P', self._p_amb, "hydrogen")
        h_co_calc_out = CP.PropsSI('H', 'T', T_calc, 'P', p_calc, "CO")
        h_co_amb = CP.PropsSI('H', 'T', T_amb, 'P', self._p_amb, "CO")
        s_co_calc_out = CP.PropsSI('S', 'T',T_calc, 'P', p_calc, "CO")
        s_co_amb = CP.PropsSI('S', 'T', T_amb, 'P', self._p_amb, "CO")
        #calc入口camix火用:
        Ex_camix_calc_in = mass_cao_calciner_in*ex_cao_calc_in + mass_caco3_calciner_in*ex_caco3_calc_in 
        #反应温度camix火用：
        Ex_camix_calc = mass_cao_calciner_in*ex_cao_calc + mass_caco3_calciner_in*ex_caco3_calc
        #calc入口CH4火用:
        Ex_CH4_calc_in = mass_CH4_in*((h_CH4_calc_in-h_CH4_amb)-(self._T_amb+273.15)*(s_CH4_calc_in-s_CH4_amb))
        #calc出口900 ℃ H2火用:
        Ex_H2_calc_out = mass_H2_out*((h_H2_calc_out-h_H2_amb)-(self._T_amb+273.15)*(s_H2_calc_out-s_H2_amb))
        #calc出口900 ℃ CO火用:
        Ex_co_calc_out = mass_co_out*((h_co_calc_out-h_co_amb)-(self._T_amb+273.15)*(s_co_calc_out-s_co_amb))
        ex_cao_out = 1000*(self._pw._h_cao(self._T_calc) - self._pw._h_cao(self._T_amb)) - \
                     (self._T_amb+273.15)*(self._pw._s_cao(self._T_calc) - self._pw._s_cao(self._T_amb))
        #calc出口900 ℃ cao火用:
        Ex_cao_calc_out = ex_cao_out*mass_cao_out

        #calc进出口流动工质的焓㶲差 入-出 ：
        Ex_H_delta = -(Ex_co_calc_out+Ex_cao_calc_out+Ex_H2_calc_out-Ex_camix_calc_in-Ex_CH4_calc_in) 
        
        #煅烧器能量损失
        #L_calc = We + H_delta + H_chem
        #煅烧器火用损失
        I_calc = We + Ex_H_delta + Ex_chem_delta
        Ex_HEN_loss = We - I_calc + Ex_chem_delta

        results = {}
        results["T_calc"]=self._T_calc
        results["p_calc"]=self._p_amb
        results["calcination_fraction"]=self._calcination_fraction
        results["caco3_mole_fraction_calciner_inlet"]=self.caco3_mole_fraction_calciner_in
        results["caco3_mole_fraction_calciner_outlet"]=self._caco3_mole_fraction_calciner_out

        results["mole_camix_in"]=mole_camix_in
        results["mole_camix_circulated"]=mole_camix_circulated
        results["mole_caco3_make_up"]=mole_caco3_make_up
        results["mole_caco3_calciner_in"]=mole_caco3_calciner_in
        results["mole_cao_calciner_in"]=mole_cao_calciner_in
        results["mole_camix_calciner_in"]=mole_camix_calciner_in
        results["mole_CH4_in"]=mole_CH4_in
        results["mole_cao_out"]=mole_cao_out
        results["mole_H2_out"]=mole_H2_out
        results["mole_co_out"]=mole_co_out

        results["mass_camix_in"]=mass_camix_in
        results["mass_camix_circulated"]=mass_camix_circulated
        results["mass_caco3_make_up"]=mass_caco3_make_up
        results["mass_caco3_calciner_in"]=mass_caco3_calciner_in
        results["mass_cao_calciner_in"]=mass_cao_calciner_in
        results["mass_camix_calciner_in"]=mass_camix_calciner_in
        results["mass_CH4_in"] = mass_CH4_in
        results["mass_cao_out"]=mass_cao_out
        results["mass_caco3_out"]=mass_caco3_out
        results["mass_H2_out"]=mass_H2_out
        results["mass_co_out"]=mass_co_out
        
        results["calc_out_gas_name"]=calc_out_gas_name
        results["mole_calcination"]=mole_caco3_calciner_in
        
        results["T_camix_calc_in"] = T_camix_calc_in
        results["T_CH4_calc_in"] = T_CH4_calc_in
        results["delta_H_Tcalc"] = delta_H_r_Tcalc
        results["Qe_calc"] = Qe
        results["Ex_Qcalc"] = Ex_Qcalc
        results["We_calc"] = We
        results["We_calc_CaCO3"] = We_CaCO3
        results["Q_HEN_loss"]=Q_HEN_loss
        results["Ex_HEN_loss"]=Ex_HEN_loss
        results["E_W_to_Q"] = E_W_to_Q    #电到热的能损失
        results["Ex_W_to_Q"] = Ex_W_to_Q  #电到热的㶲损失
        results["E_chem"] = E_chem          #化学能  
        results["H_chem"] = H_chem
        results["Ex_chem_delta_1"] = Ex_chem_delta_1   #化学用
        results["H_delta"] = H_delta
        results["Ex_chem_delta"] = Ex_chem_delta   #化学用
        results["H_delta"] = H_delta
        results["Ex_H_delta"] = Ex_H_delta
        #results["Ex_camix_delta"] = Ex_camix_delta
        #results["L_calc"] = L_calc
        results["I_calc"] = I_calc
        results["En_chem_CH4"] = En_chem_CH4
        results["En_chem_H2"] = En_chem_H2
        results["En_chem_CO"] = En_chem_CO
        results["Ex_chem_CH4"] = Ex_chem_CH4
        results["Ex_chem_H2"] = Ex_chem_H2
        results["Ex_chem_CO"] = Ex_chem_CO
        return results

    def reaction_heat(self,T_calc,p_calc):
        Tref = self._T_amb
        Tcalc = T_calc
        pcalc = p_calc
        cp_caco3_mean = self._pw.cp0mass_mean("caco3", Tref, Tcalc)
        cp_cao_mean = self._pw.cp0mass_mean("cao", Tref, Tcalc)
        # q1=(cp_cao_mean*M_cao-cp_caco3_mean*M_caco3)*(Tcalc-Tref)
        # q2=(CP.PropsSI('H', 'T', Tcalc+273.15, 'P', pcalc, "REFPROP::co2") -
        #       CP.PropsSI('H', 'T', Tref+273.15, 'P', pcalc, "REFPROP::co2"))*M_CO2
        # delta_H_Tr=self._delta_H_Tref+q1+q2
        delta_H_Tr_1 = self._delta_H_Tref_CaO+(cp_cao_mean*M_cao-cp_caco3_mean*M_caco3)*(Tcalc-Tref)\
            + (CP.PropsSI('H', 'T', Tcalc+273.15, 'P', pcalc, "co2") -
                CP.PropsSI('H', 'T', Tref+273.15, 'P', pcalc, "co2"))*M_CO2
        delta_H_CO2 = (CP.PropsSI('H', 'T', Tcalc+273.15, 'P', pcalc, "co2") -
                       CP.PropsSI('H', 'T', Tref+273.15, 'P', pcalc, "co2"))*M_CO2
        delta_H_CH4 = (CP.PropsSI('H', 'T', Tcalc+273.15, 'P', pcalc, "METHANE") -
                       CP.PropsSI('H', 'T', Tref+273.15, 'P', pcalc, "METHANE"))*M_CH4
        delta_H_CO = (CP.PropsSI('H', 'T', Tcalc+273.15, 'P', pcalc, "CO") -
                       CP.PropsSI('H', 'T', Tref+273.15, 'P', pcalc, "CO"))*M_CO
        delta_H_H2 = (CP.PropsSI('H', 'T', Tcalc+273.15, 'P', pcalc, "hydrogen") -
                       CP.PropsSI('H', 'T', Tref+273.15, 'P', pcalc, "hydrogen"))*M_H2
        delta_H_Tr_2 = self._delta_H_Tref_CH4 + 2*delta_H_H2 + 2*delta_H_CO - delta_H_CH4 - delta_H_CO2
        delta_H_Tr = delta_H_Tr_1 + delta_H_Tr_2
        return delta_H_Tr           #CaCO3 + H2 → CaO + CO + H2O
    
    def reaction_heat_CaCO3(self,T_calc,p_calc):
        Tref = self._T_amb
        Tcalc = T_calc
        pcalc = p_calc
        cp_caco3_mean = self._pw.cp0mass_mean("caco3", Tref, Tcalc)
        cp_cao_mean = self._pw.cp0mass_mean("cao", Tref, Tcalc)
        # q1=(cp_cao_mean*M_cao-cp_caco3_mean*M_caco3)*(Tcalc-Tref)
        # q2=(CP.PropsSI('H', 'T', Tcalc+273.15, 'P', pcalc, "REFPROP::co2") -
        #       CP.PropsSI('H', 'T', Tref+273.15, 'P', pcalc, "REFPROP::co2"))*M_CO2
        # delta_H_Tr=self._delta_H_Tref+q1+q2
        delta_H_Tr_1 = self._delta_H_Tref_CaO+(cp_cao_mean*M_cao-cp_caco3_mean*M_caco3)*(Tcalc-Tref)\
            + (CP.PropsSI('H', 'T', Tcalc+273.15, 'P', pcalc, "co2") -
                CP.PropsSI('H', 'T', Tref+273.15, 'P', pcalc, "co2"))*M_CO2
        return delta_H_Tr_1          #CaCO3 → CaO + CO2
    
    def CH4_fan_power(self, Ti, pi, po, mass_rate):
        hi = CP.PropsSI('H', 'T', Ti+273.15, 'P', pi, "METHANE")
        si = CP.PropsSI('S', 'T', Ti+273.15, 'P', pi, "METHANE")
        ho_s = CP.PropsSI('H', 'P', po, 'S', si, "METHANE")  #等熵
        ho_c = (ho_s-hi)/self._isentropic_eff_fan_CH4+hi
        To = CP.PropsSI('T', 'P', po, 'H', ho_c, "METHANE")-273.15
        W = ((ho_s-hi)/(self._isentropic_eff_fan_CH4*self._mechanical_eff))*mass_rate
        results = {}
        results["p_CH4_fan_out"] = po
        results["T_CH4_fan_out"] = To
        results["CH4_fan_power"] = W
        return results

    def conveying_power(self, m_camix_i,m_cao_o):
        return self._convey_consumption*self._storage_carbonator_distance * \
               (m_camix_i+m_cao_o)
    
    def cooling_power(self, cold_utility):
        return self._cooling_eff*cold_utility
    

class Braytoncycle(object):
    def __init__(self, parameters) -> None:
        self._pw = Cp0mass_Wrapper( parameters["flue_gas_composition"], parameters["decarbonized_rate"])
        self._flue_gas_composition = self._pw._norm_flue_gas_composition_s

        self._isentropic_eff_comp = parameters["isentropic_eff_comp"]     #压缩机等熵效率
        self._isentropic_eff_turb = parameters["isentropic_eff_turb"]     #透平等熵效率
        self._mechanical_eff = parameters["mechanical_eff"]               #机械效率
        self._delta_T_HEX = parameters["delta_T_HEX"]  #最小换热温差
        self._HEX_loss_eff = parameters["HEX_loss_eff"]  #换热损失
        self._T_carb = parameters["T_carb"]
        self._T_amb = parameters["T_amb"]
        self._p_amb = parameters["p_amb"]
        self._T_L = parameters["T_L"]  #低温
        self._p_bray_L = parameters["p_bray_L"]      #低压
        self._carbonator_eff = parameters["carbonator_eff"]
        self._Q = parameters["Q"]
        self._T_M = parameters["T_industrial_waste_heat"]  #工业余热温度
        self._m_flue_gas = parameters["m_flue_gas"] 

    def solve(self, inputs):
        self._p_bray_H = inputs["p_bray_H"]      #高压
        self._p_bray_MH = inputs["p_bray_MH"]    #中高压
        self._p_bray_ML = inputs["p_bray_ML"]    #中低压
        self._p_carb = inputs["p_carb"] 
        a = inputs["split_ratio"]
        b = 1 - inputs["split_ratio"]
        results = {}
        results["delta_T_HEX"] = self._delta_T_HEX
        results["T_L"] = self._T_L
        results["p_L"] = self._p_bray_L
        results["p_ML"] = inputs["p_bray_ML"]
        results["p_MH"] = inputs["p_bray_MH"]
        results["p_H"] = inputs["p_bray_H"]
        results["T_industrial_waste_heat"] = self._T_M
        results["m_flue_gas"] = self._m_flue_gas
        results["split_ratio"] = a 
       
        #Basic input data
        initialvalue = self.initialvalue()
        results["initialvalue"] = initialvalue

        #Turbine1 is the starting point  入：高温高压1  出：中高温中高压2
        turbine_1 = self.turbine(self._T_carb-self._delta_T_HEX,    #T_in
                                        self._p_bray_H,             #p_in
                                        self._p_bray_MH)            #p_out
        results["Turbine_1"] = turbine_1

        #heater2(carb)  入： 中高温中高压2   出：高温中高压3
        T_heater2_in=results["Turbine_1"]["T_out"]
        heater_2=self.heater(T_heater2_in,                       #T_in
                                self._T_carb-self._delta_T_HEX,  #T_out
                                self._p_bray_MH)                 #p
        results["Heater_2"] = heater_2

        #Turbine2  入：高温中高压3  出：中高温低压4
        turbine_2 = self.turbine(self._T_carb-self._delta_T_HEX,   #T_in
                                    self._p_bray_MH,               #p_in
                                    self._p_bray_L)                #p_out
        results["Turbine_2"] = turbine_2

        #High heat_recovery   热入：中高温低压4  热出：中温低压5  冷入：中温高压12  冷出：中高温高压13
        T_turb2_out=results["Turbine_2"]["T_out"]
        high_heat_recovery=self.heat_recovery(1,T_turb2_out,   #T_hot_in
                                            self._T_M,         #T_hot_out
                                            self._p_bray_L,    #p_low (hot)
                                            self._p_bray_H)    #p_high (cold)
        results["high_heat_recovery"] = high_heat_recovery

        #heater1(carb) 入：中高温高压17   出：高温高压1
        T_heater1_in = results["high_heat_recovery"]["T_cold_out"]
        heater_1 = self.heater(T_heater1_in,               #T_in
                         self._T_carb-self._delta_T_HEX,   #T_out
                         self._p_bray_H)                   #p
        results["Heater_1"] = heater_1

        #compressor1   入：低温低压10  出：中低温中低压11
        compressor_1 = self.compressor(self._T_L,        #T_in 
                                        self._p_bray_L,  #p_in
                                        self._p_bray_ML) #p_out
        results["Compressor_1"] = compressor_1

        #intercooler   入；中低温中低压11  出：低温中低压12
        T_compressor1_out=results["Compressor_1"]["T_out"]
        intercooler = self.cooler(T_compressor1_out,   #T_in
                                    self._T_L,         #T_out
                                    self._p_bray_ML)   #p
        results["Intercooler"] = intercooler

        #compressor2   入：低温中低压12   出：中低温高压13
        compressor_2 = self.compressor(self._T_L,         #T_in
                                        self._p_bray_ML,  #p_in
                                        self._p_bray_H)   #p_out
        results["Compressor_2"] = compressor_2

        #Low heat_recovery  热入：中温低压5  热出：中低温低压6  冷入：中低温高压13  冷出：中温高压14
        T_low_re_hot_out=results["Compressor_2"]["T_out"] + self._delta_T_HEX
        low_heat_recovery=self.heat_recovery(a,self._T_M,      #T_hot_in
                                         T_low_re_hot_out,     #T_hot_out
                                         self._p_bray_L,       #p_low(hot)
                                         self._p_bray_H)       #p_high(cold)
        results["low_heat_recovery"] = low_heat_recovery

        #Cooler  入；中低温低压7   出：低温低压10
        cooler = self.cooler(T_low_re_hot_out,   #T_in
                                self._T_L,       #T_out
                                self._p_bray_L)  #p
        results["Cooler"] = cooler       

        #compressor3  入：中低温低压8  出：中温高压9
        compressor_3 = self.compressor(T_low_re_hot_out,  #T_in
                                        self._p_bray_L,   #p_in
                                        self._p_bray_H)   #p_out
        results["Compressor_3"] = compressor_3

        #mixer  入：中温高压9，中温高压14    出：中温高压15
        mixer = self.mixer(results["low_heat_recovery"]["T_cold_out"],   #T_in_1
                           results["Compressor_3"]["T_out"],             #T_in_2
                           a, b ,self._p_bray_H)                         #p
        results["Mixer"] = mixer                   

        #heater3  (industrial waste heat)   入：中温高压15  出：中温高压16
        Waste_Heater = self.waste_heater(results["Mixer"]["T_out"],    #T_in
                                            self._p_bray_H)            #p                            
        results["Waste_Heater"] = Waste_Heater

        heat_in = self._Q
        evaluation_indicators = self.evaluation_indicators(results,heat_in,a)
        results["evaluation_indicators"] = evaluation_indicators

        #heater3  (industrial waste heat)   入：中温高压15  出：中温高压16
        flue_gas_name = self._pw.get_flue_gas_refprop_name() 
        Waste_heat_recovery = self.waste_heat_recovery(results["Mixer"]["T_out"],      #T_in
                                                        self._p_bray_H,                                 #p
                                                        results["evaluation_indicators"]["mass_flow"],  # m_CO2     
                                                        self._m_flue_gas,                               # m_flue_gas  
                                                        flue_gas_name )   
        results["Waste_heat_recovery"] = Waste_heat_recovery                                 

        results["W"] = {}
        results["W"]["Compressor_1"] = results["Compressor_1"]["w"]*results["evaluation_indicators"]["mass_flow"]*a
        results["W"]["Compressor_2"] = results["Compressor_2"]["w"]*results["evaluation_indicators"]["mass_flow"]*a
        results["W"]["Compressor_3"] = results["Compressor_3"]["w"]*results["evaluation_indicators"]["mass_flow"]*b
        results["W"]["Turbine_1"] = results["Turbine_1"]["w"]*results["evaluation_indicators"]["mass_flow"]
        results["W"]["Turbine_2"] = results["Turbine_2"]["w"]*results["evaluation_indicators"]["mass_flow"]
        results["W"]["Heater_1"] = results["Heater_1"]["q"]*results["evaluation_indicators"]["mass_flow"]
        results["W"]["Heater_2"] = results["Heater_2"]["q"]*results["evaluation_indicators"]["mass_flow"]
        results["W"]["high_heat_recovery"] = results["high_heat_recovery"]["q"]*results["evaluation_indicators"]["mass_flow"]
        results["W"]["low_heat_recovery"] = results["low_heat_recovery"]["q"]*results["evaluation_indicators"]["mass_flow"]
        results["W"]["Waste_Heater"] = results["Waste_Heater"]["q"]*results["evaluation_indicators"]["mass_flow"]
        results["W"]["Cooler"] = results["Cooler"]["q"]*results["evaluation_indicators"]["mass_flow"]*a
        results["W"]["Intercooler"] = results["Intercooler"]["q"]*results["evaluation_indicators"]["mass_flow"]*a
        results["W"]["Generator"] = results["evaluation_indicators"]["power"]

        results["UA"] = {}
        results["UA"]["Heater_1"] = results["Heater_1"]["ua"]*results["evaluation_indicators"]["mass_flow"]
        results["UA"]["Heater_2"] = results["Heater_2"]["ua"]*results["evaluation_indicators"]["mass_flow"]
        results["UA"]["high_heat_recovery"] = results["high_heat_recovery"]["ua"]*results["evaluation_indicators"]["mass_flow"]
        results["UA"]["low_heat_recovery"] = results["low_heat_recovery"]["ua"]*results["evaluation_indicators"]["mass_flow"]
        results["UA"]["Waste_Heater"] = results["Waste_heat_recovery"]["UA"]

        return results

    def initialvalue(self):
        results = {}
        results["isentropic_eff_comp"] = self._isentropic_eff_comp
        results["isentropic_eff_turb"] = self._isentropic_eff_turb
        results["mechanical_eff"] = self._mechanical_eff
        results["delta_T_HEX"]= self._delta_T_HEX 
        results["T_carb"] = self._T_carb
        results["p_bray_H"] = self._p_bray_H
        results["p_bray_MH"] = self._p_bray_MH
        results["p_bray_L"] = self._p_bray_L
        return results        
        
    def turbine(self, T_in, p_in, p_out):
        results = {}
        h_in = CP.PropsSI('H', 'T', T_in+273.15, 'P', p_in, "CO2")
        s_in = CP.PropsSI('S', 'T', T_in+273.15, 'P', p_in, "CO2")
        h_out_ideal = CP.PropsSI('H', 'S', s_in, 'P', p_out, "CO2")
        h_out = h_in+(h_out_ideal-h_in)*self._isentropic_eff_turb
        w = (h_out-h_in)*self._mechanical_eff       #  J/kg
        e_lost_turbine = h_out_ideal-h_in-w
        T_out = CP.PropsSI('T', 'H', h_out, 'P', p_out, "CO2")-273.15
        s_out = CP.PropsSI('S', 'H', h_out, 'P', p_out, "CO2")
        results["T_in"] = T_in
        results["T_out"] = T_out 
        results["p_in"] = p_in
        results["p_out"] = p_out
        results["h_out"] = h_out
        results["s_out"] = s_out
        results["w"] = -w
        results["energy_lost"] = -e_lost_turbine
        #results["exergy_lost_turbine"] = (self._T_amb+273.15)*(s_out-s_in)
        #results["ex_co2"]={}
        #results["ex_co2"]["in"]=self.E(t_turbine_in,p_turbine_in)
        #results["ex_co2"]["out"]=self.E(T_out,p_turbine_out)
        return results        

    def heater(self, T_in, T_out, p):
        h_in =CP.PropsSI('H', 'T', T_in+273.15,  'P', p, "CO2")
        h_out=CP.PropsSI('H', 'T', T_out+273.15, 'P', p, "CO2")
        s_out=CP.PropsSI('S', 'T', T_out+273.15, 'P', p, "CO2")
        delta_h=h_in-h_out  #吸热量
        q = -delta_h
        u = 300  # https://doi.org/10.1016/j.ecmx.2021.100116 
        deltaT1 = self._T_carb - T_out  #热入-冷出
        deltaT2 = self._T_carb - T_in   #热出-冷入
        lmtd=(deltaT1-deltaT2)/(math.log(deltaT1/deltaT2))  # 换热系数
        a = q/(u*lmtd)
        ua = q/lmtd
        results = {}
        results["T_in"] = T_in
        results["T_out"] = T_out
        results["p"] = p
        results["h_out"] = h_out
        results["s_out"] = s_out
        results["q"] = q
        results["a"] = a
        results["ua"] = ua
        a1=T_in+273.15
        a2=T_out+273.15
        results["Process_taste"]=(a1-a2-293.15*math.log(a1/a2))/(a1-a2)
        return results

    def heat_recovery(self,split_ratio,T_hot_in,T_hot_out,p_hot_l,p_cold_h):  #热流为低压，冷流为高压
        T_cold_in = T_hot_out-self._delta_T_HEX  #高压冷流入口温度

        h_hot_in = CP.PropsSI('H', 'T', T_hot_in+273.15,  'P', p_hot_l, "CO2") #低压热流入口
        s_hot_in = CP.PropsSI('S', 'T', T_hot_in+273.15,  'P', p_hot_l, "CO2") #低压热流入口
        h_hot_out = CP.PropsSI('H', 'T', T_hot_out+273.15, 'P', p_hot_l, "CO2") #低压热流出口
        s_hot_out = CP.PropsSI('S', 'T', T_hot_out+273.15, 'P', p_hot_l, "CO2") #低压热流出口
        heat_exchange_hot = h_hot_in-h_hot_out
        heat_exchange_cold= heat_exchange_hot*self._HEX_loss_eff/split_ratio
        h_cold_in = CP.PropsSI('H', 'T', T_cold_in+273.15,  'P', p_cold_h, "CO2") #高压冷流入口
        s_cold_in = CP.PropsSI('S', 'T', T_cold_in+273.15,  'P', p_cold_h, "CO2") #高压冷流入口
        h_cold_out= h_cold_in+heat_exchange_cold  #高压冷流出口
        T_cold_out= CP.PropsSI('T', 'H', h_cold_out,  'P', p_cold_h, "CO2")-273.15 #高压冷流出口
        s_cold_out= CP.PropsSI('S', 'T', T_cold_out+273.15, 'P', p_cold_h, "CO2")  #高压冷流出口
        u = 300  # https://doi.org/10.1016/j.ecmx.2021.100116 
        deltaT1 = T_hot_in - T_cold_out  #热入-冷出
        deltaT2 = T_hot_out - T_cold_in  #热出-冷入
        lmtd=(deltaT1-deltaT2)/(math.log(deltaT1/deltaT2))  # 换热系数
        q = heat_exchange_hot
        a = q/(u*lmtd)
        ua = q/lmtd
        results = {}
        results["T_hot_in"] = T_hot_in
        results["T_hot_out"] = T_hot_out 
        results["T_cold_in"] = T_cold_in
        results["T_cold_out"] = T_cold_out
        results["p_hot"] = self._p_bray_L
        results["p_cold"] = self._p_bray_H
        results["h_hot_out"] = h_hot_out
        results["s_hot_out"] = s_hot_out
        results["h_cold_out"] = h_cold_out
        results["s_cold_out"] = s_cold_out
        results["q"] = q
        results["a"] = a
        results["ua"] = ua
        results["heat_lost"] = heat_exchange_hot-heat_exchange_cold*split_ratio

        return results
    
    def waste_heater(self, T_in, p):  
        h_in = CP.PropsSI('H', 'T', T_in+273.15, 'P', p , "CO2")
        T_out = self._T_M - self._delta_T_HEX
        h_out = CP.PropsSI('H', 'T', T_out+273.15, 'P', p , "CO2")
        h_supply = h_out-h_in
        h_receive = h_supply/self._HEX_loss_eff
        h_lost= h_receive - h_supply

        results = {}
        results["T_in"] = T_in 
        results["T_out"] = T_out 
        results["q"] = h_supply
        results["p"] = p
        results["h_out"] = h_out
        results["s_out"] = CP.PropsSI('S', 'T', T_out+273.15, 'P', p, "CO2")
        results["q_lost"] = h_lost
        return results
    
    def waste_heat_recovery(self, T_in, p, m_co2, m_flue_gas, flue_gas_name):  #热流为低压，冷流为高压
        h_in = CP.PropsSI('H', 'T', T_in+273.15, 'P', p , "CO2")
        T_out = self._T_M - self._delta_T_HEX
        h_out = CP.PropsSI('H', 'T', T_out+273.15, 'P', p , "CO2")
        Q = (h_out-h_in)*m_co2
        Q_receive = Q/self._HEX_loss_eff
        Q_lost= Q - Q_receive

        fluid = flue_gas_name
        T_flue_gas_in = self._T_M
        h_flue_gas_in = CP.PropsSI('H', 'T', T_flue_gas_in+273.15, 'P', self._p_amb , fluid)
        h_flue_gas_out = (h_flue_gas_in*m_flue_gas - Q)/m_flue_gas
        T_flue_gas_out = CP.PropsSI('T', 'H', h_flue_gas_out, 'P', self._p_amb , fluid) - 273.15
        
        u = 300 # https://doi.org/10.1016/j.ecmx.2021.100116 
        deltaT1 = T_flue_gas_in - T_out  #热入-冷出
        deltaT2 = T_flue_gas_out - T_in  #热出-冷入
        lmtd=(deltaT1-deltaT2)/(math.log(deltaT1/deltaT2))  # 换热系数
        A = Q/(u*lmtd)
        UA = Q/lmtd

        results = {}
        results["m_co2"] = m_co2
        results["m_flue_gas"] = m_flue_gas
        results["T_in"] = T_in 
        results["T_out"] = T_out 
        results["T_flue_gas_in"] = T_flue_gas_in
        results["T_flue_gas_out"] = T_flue_gas_out

        results["p"] = p
        results["h_out"] = h_out
        results["s_out"] = CP.PropsSI('S', 'T', T_out+273.15, 'P', p, "CO2")
        results["Q"] = Q
        results["A"] = A
        results["UA"] = UA
        results["Q_lost"] = Q_lost
        return results

    def compressor(self, T_in, p_in, p_out):
        h_in = CP.PropsSI('H', 'T', T_in+273.15, 'P', p_in, "CO2")
        s_in = CP.PropsSI('S', 'T', T_in+273.15, 'P', p_in, "CO2")
        h_out_ideal = CP.PropsSI('H', 'S', s_in, 'P', p_out, "CO2")
        h_out = h_in+(h_out_ideal-h_in)/self._isentropic_eff_comp
        w = (h_out-h_in)/self._mechanical_eff
        energy_lost = w*(1-self._mechanical_eff*self._isentropic_eff_comp)
        T_out = CP.PropsSI('T', 'H', h_out, 'P', p_out, "CO2")-273.15
        s_out = CP.PropsSI('S', 'H', h_out, 'P', p_out, "CO2")
        results = {}
        results["T_in"] = T_in 
        results["T_out"] = T_out 
        results["p_in"] = p_in
        results["p_out"] = p_out
        results["h_in"] = h_in
        results["s_in"] = s_in
        results["h_out"] = h_out
        results["s_out"] = s_out
        results["w"] = w
        results["energy_lost"] = energy_lost
        #results["exergy_lost_compressor"] = (self._T_amb+273.15)*(s_out-s_in)
        #results["ex_co2"]={}
        #results["ex_co2"]["in"]=self.E(T_in,p_in)
        #results["ex_co2"]["out"]=self.E(T_out,p_out)
        return results

    def cooler(self,T_in,T_out,p):
        results = {}
        results["T_in"] = T_in
        results["T_out"] = T_out
        results["p"] = p
        results["h_in"] = CP.PropsSI('H', 'T', T_in+273.15, 'P', p, "CO2")
        results["s_in"] = CP.PropsSI('S', 'T', T_in+273.15, 'P', p, "CO2")
        results["h_out"] = CP.PropsSI('H', 'T', T_out+273.15, 'P', p, "CO2")
        results["s_out"] = CP.PropsSI('S', 'T', T_out+273.15, 'P', p, "CO2")
        results["q"] = results["h_in"]-results["h_out"]
        '''
        results["exergy_lost"] =((results["h_cooling_tower_in"]-results["h_cooling_tower_out"])
                                 -(self._T_amb+273.15)*(results["s_cooling_tower_in"]-
                                                        results["s_cooling_tower_out"]))
        results["ex_co2"]={}
        results["ex_co2"]["in"]=self.E(T_in,p)
        results["ex_co2"]["out"]=self.E(T_out,p)
        '''
        return results

    def mixer(self,T_in_1,T_in_2,m1,m2,p):
        results={}
        h_in_1 = CP.PropsSI('H', 'T', T_in_1+273.15, 'P', p, "REFPROP::co2")
        h_in_2 = CP.PropsSI('H', 'T', T_in_2+273.15, 'P', p, "REFPROP::co2")
        h = (h_in_1*m1+h_in_2*m2)/(m1+m2)
        T_out = CP.PropsSI('T', 'H', h,  'P', p, "REFPROP::co2")-273.15
        T_out = (m1*T_in_1+m2*T_in_2)/(m1+m2)
        results["T_in_1"] = T_in_1
        results["T_in_2"] = T_in_2
        results["T_out"] = T_out
        results["p"] = p
        return results
   
    def evaluation_indicators(self, results, Q, split_ratio):
        eva={}
        eva["carb_lost"] = Q*(1-self._carbonator_eff)
        '''
        eva["h_lost_benchmark"]=(results["High_h_recovery"]["h_lost_recovery"]
                                 +results["Low_h_recovery"]["h_lost_recovery"]
                                 +results["heat_recovery"]["h_lost_heat_recovery"])
        eva["e_lost_benchmark"]=(results["primary_turbine"]["e_lost_turbine"]
                                 +results["secondary_turbine"]["e_lost_turbine"]
                                 +results["primary_compressor"]["e_lost_compressor"]
                                 +results["secondary_compressor"]["e_lost_compressor"])
        eva["lost_benchmark"]=eva["h_lost_benchmark"]+eva["e_lost_benchmark"]
        '''
        
        eva["w_comp"]= (results["Compressor_1"]["w"]+results["Compressor_2"]["w"])*split_ratio + \
                        results["Compressor_3"]["w"]*(1-split_ratio)
        eva["w_turb"]= (results["Turbine_1"]["w"]
                        +results["Turbine_2"]["w"])
        eva["q_carb"]=(results["Heater_1"]["q"]
                       +results["Heater_2"]["q"])

        eva["Q_carb"]=Q*self._carbonator_eff
        eva["mass_flow"]=eva["Q_carb"]/eva["q_carb"]
        eva["Q_Waste_Heater"] = results["Waste_Heater"]["q"]*eva["mass_flow"]
        eva["power"]=(eva["w_turb"]-eva["w_comp"])*eva["mass_flow"]
        eva["Ex_Q_carb"] = eva["Q_carb"]*(1-(self._T_amb+273.15)/(self._T_carb+273.15))
        eva["Ex_Q_Waste_Heater"] = eva["Q_Waste_Heater"]*(1-(self._T_amb+273.15)/(self._T_M+273.15))
        eva["energy_efficiency"]=(eva["power"])/(eva["Q_carb"]+eva["Q_Waste_Heater"])
        eva["brayton_eff"] = (eva["power"])/(eva["Ex_Q_carb"]+eva["Ex_Q_Waste_Heater"])

        return eva


if __name__ == '__main__':
    parameters = dict()
    flue_gas_composition = dict()
    flue_gas_composition["co2"] = 0.1338
    flue_gas_composition["o2"] = 0.0384
    flue_gas_composition["n2"] = 0.6975
    parameters["flue_gas_composition"] = flue_gas_composition
    parameters["decarbonized_rate"] = 0.9
    parameters["isentropic_eff_fan"] = 0.8
    parameters["mechanical_eff"] = 0.97
    parameters["calciner_eff"] = 0.96
    parameters["CH4_pressure_loss_ratio"]=0.01
    parameters["CH4_out_pressure_loss_ratio"]=0.02
    parameters["calciner_pressure_loss"]=15e3
    parameters["convey_consumption"] = 10e3/100
    parameters["storage_carbonator_distance"] = 100
    parameters["T_amb"] = 20
    parameters["p_amb"] = 101325
    parameters["T_calc"] = 700
    parameters["delta_T_pinch"] = 15
    parameters["cooling_eff"]=0.008
    parameters["T_CH4_in"] = parameters["T_amb"]
    parameters["calciner_capacity_factor"] = 1
    parameters["CaCO3_storage_duration_hours"] = 8
    #parameters["mass_camix_in"] = 65.47873806500986

    calcs = CalcinerSide(parameters)
    inputs = dict()
    inputs["cao_conversion"] = 0.3
    inputs["mass_camix"] = 82.40969064062475
    #inputs["mass_camix"] = 65.47873806500986 
    results = calcs.solve(inputs)
    print(results)
    
