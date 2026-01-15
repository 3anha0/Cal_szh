from pathlib import Path  
import sys
CaLRepo = Path.cwd().parent.parent.parent
#print(CaLRepo)
sys.path.append(f"{CaLRepo}/utilities/")


from pyPinch import PyPinch
import pandas as pd
import CoolProp.CoolProp as CP
from Cp0massWrapper import Cp0mass_Wrapper
from pyMakeUpFlowBalaner import Make_Up_Flow_Balaner


class Pinch_point_analyzer_carb(object):
    def __init__(self, inputs) -> None:
        self._X=inputs["cao_conversion"]
        make_up_balaner=Make_Up_Flow_Balaner()
        make_up_results=make_up_balaner.solve(self._X)
        self._Y=make_up_results["caco3_mole_fraction_calciner_outlet"] #Y 0

        self._materials=["Ca","Gas","Gas","Ca",]
        self._HTCs={"Ca":300,"Gas":600}

        self._m_camix_out_H = inputs["m_camix_out"]
        self._m_camix_in_C = inputs["m_cao_in"]
        self._m_decarbonized_flue_gas = inputs["m_deconbonized_flue_gas_out"]
        self._m_flue_gas_in = inputs["m_flue_gas_in"]

        self._T_carb = inputs["T_carb"]
        self._p_amb = inputs["p_amb"]
        self._T_amb = inputs["T_amb"]
        self._T_flue_gas_fan_out = inputs["T_flue_gas_fan_out"]  
        self._p_flue_gas_fan_out = inputs["p_flue_gas_fan_out"]
        self._T_flue_gas_reactor_in = inputs["T_flue_gas_reactor_in"]
        self._T_cao_reactor_in = inputs["T_cao_reactor_in"]
        self._T_decarbonized_flue_gas_out = inputs["T_decarbonized_flue_gas_out"]
        self._p_decarbonized_flue_gas_out = self._p_amb
        self._T_delta_pinch = inputs["T_delta_pinch"]

        self._p_carb_o = inputs["p_carb_o"]
        self._p_carb_i = inputs["p_carb_i"]
        #self._HTCW=inputs["HTCW"]
        #self._HRCP=inputs["HRCP"]

        self._pw = Cp0mass_Wrapper(inputs["flue_gas_composition"], inputs["deconbonized_rate"])
        self._flue_gas_composition = self._pw._norm_flue_gas_composition_s
        self._deconbonized_rate = inputs["deconbonized_rate"]

        pinch_point_data = {}
        pinch_point_data["TSUPPLY"] = {}
        pinch_point_data["TTARGET"] = {}
        pinch_point_data["ENERGY"] = {}
        pinch_point_data["FLOWRATE"] = {}
        pinch_point_data["CP"] = {}

        ## H1: Camix out: CaCO3+CaO_unr
        pinch_point_data["TSUPPLY"]["H_CaM"] = self._T_carb
        pinch_point_data["TTARGET"]["H_CaM"] = self._T_amb
        pinch_point_data["FLOWRATE"]["H_CaM"] = self._m_camix_out_H
        pinch_point_data["CP"]["H_CaM"] = self._m_camix_out_H*self._pw.cp_camix_mean(self._T_amb,self._T_carb,self._X)
        pinch_point_data["ENERGY"]["H_CaM"] =pinch_point_data["CP"]["H_CaM"]*(self._T_carb-self._T_amb)
        
        # H2: decarbonized flue gas
        pinch_point_data["TSUPPLY"]["H_flue_gas_decarb"] = self._T_carb
        pinch_point_data["TTARGET"]["H_flue_gas_decarb"] = self._T_decarbonized_flue_gas_out
        pinch_point_data["FLOWRATE"]["H_flue_gas_decarb"] = self._m_decarbonized_flue_gas
        decarb_flue_gas_name = self._pw.get_decarbonized_flue_gas_refprop_name()
        pinch_point_data["ENERGY"]["H_flue_gas_decarb"] = self._m_decarbonized_flue_gas * \
            (CP.PropsSI('H', 'T', self._T_carb+273.15,
                        'P', self._p_carb_o, decarb_flue_gas_name) -
             CP.PropsSI('H', 'T', self._T_decarbonized_flue_gas_out + 273.15,
                        'P', self._p_decarbonized_flue_gas_out, decarb_flue_gas_name))
        pinch_point_data["CP"]["H_flue_gas_decarb"] = pinch_point_data["ENERGY"]["H_flue_gas_decarb"] / \
            (self._T_carb-self._T_decarbonized_flue_gas_out)

        # C1: flue gas
        pinch_point_data["TSUPPLY"]["C_flue_gas"] = self._T_flue_gas_fan_out  # todo:T_flue_gas_fan_out
        pinch_point_data["TTARGET"]["C_flue_gas"] = self._T_flue_gas_reactor_in
        pinch_point_data["FLOWRATE"]["C_flue_gas"] = self._m_flue_gas_in
        flue_gas_name = self._pw.get_flue_gas_refprop_name()
        pinch_point_data["ENERGY"]["C_flue_gas"] = self._m_flue_gas_in * \
            (CP.PropsSI('H', 'T', self._T_flue_gas_reactor_in+273.15,
                        'P', self._p_carb_i, flue_gas_name) -
             CP.PropsSI('H', 'T', self._T_flue_gas_fan_out+273.15,
                        'P', self._p_flue_gas_fan_out, flue_gas_name))
        pinch_point_data["CP"]["C_flue_gas"] = pinch_point_data["ENERGY"]["C_flue_gas"] / \
            (self._T_flue_gas_reactor_in-self._T_flue_gas_fan_out)

        ## C2: Camix in: CaO
        pinch_point_data["TSUPPLY"]["C_CaO"] = self._T_amb
        pinch_point_data["TTARGET"]["C_CaO"] = self._T_cao_reactor_in
        pinch_point_data["FLOWRATE"]["C_CaO"] = self._m_camix_in_C
        pinch_point_data["CP"]["C_CaO"] = self._m_camix_in_C*self._pw.cp_camix_mean(self._T_amb,self._T_cao_reactor_in,self._Y)
        pinch_point_data["ENERGY"]["C_CaO"] =pinch_point_data["CP"]["C_CaO"]*(self._T_cao_reactor_in-self._T_amb)

        self._pinch_point_data = pinch_point_data

    def write_pyPinch_data_csv(self, path):
        data = {}
        data["CP"] = self._pinch_point_data["CP"]
        data["TSUPPLY"] = self._pinch_point_data["TSUPPLY"]
        data["TTARGET"] = self._pinch_point_data["TTARGET"]
        df = pd.DataFrame(data)
        df["CP"] = df["CP"]/1000
        df.to_csv(path, index=False)
        with open(path, "r+") as fp:
            lines = fp.readlines()
            lines.insert(0, f'Tmin, {self._T_delta_pinch},\n')
            fp.seek(0)
            fp.writelines(lines)

    #将各流股的热容流率和温度数据转换为文本格式，并在文本开头插入最小夹点温差。
    def write_pyPinch_data_text(self):
        data = {}
        data["CP"] = self._pinch_point_data["CP"]
        data["TSUPPLY"] = self._pinch_point_data["TSUPPLY"]
        data["TTARGET"] = self._pinch_point_data["TTARGET"]
        df = pd.DataFrame(data)
        df["CP"] = df["CP"]/1000
        text = df.to_string(index=False)
        text = f'Tmin {self._T_delta_pinch} \n'+text
        return text

    def _myRound(self,a,ndigital=3):
        return round(a,ndigital)

    def solve(self, input_text):
        pinch = PyPinch(input_text)
        # pinch.shiftTemperatures()
        # pinch.constructTemperatureInterval()
        # pinch.constructProblemTable()
        # pinch.constructHeatCascade()
        # pinch.constructShiftedCompositeDiagram()
        # pinch.constructCompositeDiagram()
        # pinch.constructGrandCompositeCurve()
        # HIntervalTable=pinch.constructEnthalpyIntervalTable()
        pinch.solve()
        hot_util = pinch.hotUtility*1e3  # W
        cold_util=pinch.coldUtility*1e3  # W
        HIntervalTable=pinch.EnthaphyIntervalTable #热量区间表格
        streamPropertyTable=[]
        for i,stream in enumerate(pinch.streams):
            record={}
            record["type"]=stream["type"]
            record["MCP"]=stream["cp"]
            record["HTC"]=self._HTCs[self._materials[i]]
            streamPropertyTable.append(record)
        for record in HIntervalTable:
            hotStreams=record["hotStreams"]
            hotHTCs=[streamPropertyTable[i]["HTC"] for i in hotStreams]
            hotMCPs=[streamPropertyTable[i]["MCP"] for i in hotStreams]
            coldStreams=record["coldStreams"]
            coldHTCs=[streamPropertyTable[i]["HTC"] for i in coldStreams]
            coldMCPs=[streamPropertyTable[i]["MCP"] for i in coldStreams]
            record["hotQi"]=[self._myRound(cp*(record["hotshiftedTs"]-record["hotshiftedTt"])) for cp in hotMCPs]
            record["coldQi"]=[self._myRound(cp*(record["coldshiftedTt"]-record["coldshiftedTs"])) for cp in coldMCPs]
            hotHXA=[]
            coldHXA=[]
            for i,Qi in enumerate(record["hotQi"]):
                hotHXA.append(self._myRound(Qi/record["LMTD"]/hotHTCs[i]*1000))
            for i,Qi in enumerate(record["coldQi"]):
                coldHXA.append(self._myRound(Qi/record["LMTD"]/coldHTCs[i]*1000))
            record["hotHXA"]=hotHXA
            record["coldHXA"]=coldHXA

        totalHXA=0
        for record in HIntervalTable:
            for HXA in record["hotHXA"]:
                totalHXA=totalHXA+HXA
            for HXA in record["coldHXA"]:
                totalHXA=totalHXA+HXA

        return hot_util, cold_util,totalHXA

class Pinch_point_analyzer_calc(object):
    def __init__(self, inputs) -> None:
        cao_conversion = inputs["cao_conversion"]
        self._X=inputs["mole_caco3_calciner_in"]/inputs["mole_camix_calciner_in"]
        make_up_balaner=Make_Up_Flow_Balaner()
        make_up_results=make_up_balaner.solve(cao_conversion)
        self._Y=make_up_results["caco3_mole_fraction_calciner_outlet"] #Y 0
        self._calc_out_gas_name = inputs["calc_out_gas_name"]

        self._materials=["Ca","Gas","Gas","Ca",]
        self._HTCs={"Ca":300,"Gas":600}

        self._m_camix_in_C = inputs["mass_camix_in"]
        self._m_CH4_in_C = inputs["mass_CH4_in"]
        self._m_caO_out_H = inputs["mass_cao_out"]
        self._m_H2_out_H = inputs["mass_H2_out"]
        self._m_co_out_H = inputs["mass_co_out"]
        self._m_gas_out_H = inputs["mass_H2_out"]+inputs["mass_co_out"]

        self._T_calc = inputs["T_calc"]
        self._p_amb = inputs["p_amb"]
        self._T_amb = inputs["T_amb"]
        self._T_CH4_fan_out = inputs["T_CH4_fan_out"]  
        self._p_CH4_fan_out = inputs["p_CH4_fan_out"]
        self._T_CH4_calc_in = inputs["T_CH4_calc_in"]
        self._T_camix_calc_in = inputs["T_camix_calc_in"]
        self._T_gas_out = inputs["T_H2_out"]
        self._p_gas_out = self._p_amb
        self._delta_T_pinch = inputs["delta_T_pinch"]

        self._p_calc_o = inputs["p_calc_o"]
        self._p_calc_i = inputs["p_calc_i"]

        self._pw = Cp0mass_Wrapper(inputs["flue_gas_composition"], inputs["deconbonized_rate"])

        pinch_point_data = {}
        pinch_point_data["TSUPPLY"] = {}
        pinch_point_data["TTARGET"] = {}
        pinch_point_data["ENERGY"] = {}
        pinch_point_data["FLOWRATE"] = {}
        pinch_point_data["CP"] = {}

        ## H1: CaO out 
        pinch_point_data["TSUPPLY"]["H_CaO"] = self._T_calc
        pinch_point_data["TTARGET"]["H_CaO"] = self._T_amb
        pinch_point_data["FLOWRATE"]["H_CaO"] = self._m_caO_out_H
        pinch_point_data["CP"]["H_CaO"] = self._m_caO_out_H*self._pw.cp_camix_mean(self._T_amb,self._T_calc,self._Y)
        pinch_point_data["ENERGY"]["H_CaO"] =pinch_point_data["CP"]["H_CaO"]*(self._T_calc-self._T_amb)
        
        # H2: gas out : H2,CO
        pinch_point_data["TSUPPLY"]["H_gas"] = self._T_calc
        pinch_point_data["TTARGET"]["H_gas"] = self._T_gas_out
        pinch_point_data["FLOWRATE"]["H_gas"] = self._m_gas_out_H
        gas_out_name = self._calc_out_gas_name
        #pinch_point_data["ENERGY"]["H_gas"] = self._m_gas_out_H*\
        #            (CP.PropsSI('H', 'T', self._T_calc+273.15,'P', self._p_calc_o, gas_out_name) - \
        #            CP.PropsSI('H', 'T', self._T_H2_out + 273.15,'P', self._p_H2_out, gas_out_name))
        pinch_point_data["ENERGY"]["H_gas"] = \
            self._m_H2_out_H*(CP.PropsSI('H', 'T', self._T_calc+273.15,'P', self._p_calc_o, "hydrogen") - \
                             CP.PropsSI('H', 'T', self._T_gas_out + 273.15,'P', self._p_gas_out, "hydrogen"))+\
            self._m_co_out_H*(CP.PropsSI('H', 'T', self._T_calc+273.15,'P', self._p_calc_o, "CO") -\
                             CP.PropsSI('H', 'T', self._T_gas_out+273.15,'P', self._p_gas_out, "CO"))
        pinch_point_data["CP"]["H_gas"] = pinch_point_data["ENERGY"]["H_gas"] / \
            (self._T_calc-self._T_gas_out)

        # C1: CH4
        pinch_point_data["TSUPPLY"]["C_CH4"] = self._T_CH4_fan_out  # todo:T_flue_gas_fan_out
        pinch_point_data["TTARGET"]["C_CH4"] = self._T_CH4_calc_in
        pinch_point_data["FLOWRATE"]["C_CH4"] = self._m_CH4_in_C
        pinch_point_data["ENERGY"]["C_CH4"] = self._m_CH4_in_C * \
            (CP.PropsSI('H', 'T', self._T_CH4_calc_in+273.15,'P', self._p_calc_i, "METHANE") -\
             CP.PropsSI('H', 'T', self._T_CH4_fan_out+273.15,'P', self._p_CH4_fan_out, "METHANE"))
        pinch_point_data["CP"]["C_CH4"] = pinch_point_data["ENERGY"]["C_CH4"] / \
            (self._T_CH4_calc_in-self._T_CH4_fan_out)

        ## C2: Camix in: CaO+CaCO3
        pinch_point_data["TSUPPLY"]["C_CaM"] = self._T_amb
        pinch_point_data["TTARGET"]["C_CaM"] = self._T_camix_calc_in
        pinch_point_data["FLOWRATE"]["C_CaM"] = self._m_camix_in_C
        pinch_point_data["CP"]["C_CaM"] = self._m_camix_in_C*self._pw.cp_camix_mean(self._T_amb,self._T_camix_calc_in,self._X)
        pinch_point_data["ENERGY"]["C_CaM"] =pinch_point_data["CP"]["C_CaM"]*(self._T_camix_calc_in-self._T_amb)

        self._pinch_point_data = pinch_point_data

    def write_pyPinch_data_csv(self, path):
        data = {}
        data["CP"] = self._pinch_point_data["CP"]
        data["TSUPPLY"] = self._pinch_point_data["TSUPPLY"]
        data["TTARGET"] = self._pinch_point_data["TTARGET"]
        df = pd.DataFrame(data)
        df["CP"] = df["CP"]/1000
        df.to_csv(path, index=False)
        with open(path, "r+") as fp:
            lines = fp.readlines()
            lines.insert(0, f'Tmin, {self._delta_T_pinch},\n')
            fp.seek(0)
            fp.writelines(lines)

    #将各流股的热容流率和温度数据转换为文本格式，并在文本开头插入最小夹点温差。
    def write_pyPinch_data_text(self):
        data = {}
        data["CP"] = self._pinch_point_data["CP"]
        data["TSUPPLY"] = self._pinch_point_data["TSUPPLY"]
        data["TTARGET"] = self._pinch_point_data["TTARGET"]
        df = pd.DataFrame(data)
        df["CP"] = df["CP"]/1000
        text = df.to_string(index=False)
        text = f'Tmin {self._delta_T_pinch} \n'+text
        return text

    def _myRound(self,a,ndigital=3):
        return round(a,ndigital)

    def solve(self, input_text):
        pinch = PyPinch(input_text)
        # pinch.shiftTemperatures()
        # pinch.constructTemperatureInterval()
        # pinch.constructProblemTable()
        # pinch.constructHeatCascade()
        # pinch.constructShiftedCompositeDiagram()
        # pinch.constructCompositeDiagram()
        # pinch.constructGrandCompositeCurve()
        # HIntervalTable=pinch.constructEnthalpyIntervalTable()
        pinch.solve()
        hot_util = pinch.hotUtility*1e3  # W
        cold_util=pinch.coldUtility*1e3  # W
        HIntervalTable=pinch.EnthaphyIntervalTable #热量区间表格
        streamPropertyTable=[]
        for i,stream in enumerate(pinch.streams):
            record={}
            record["type"]=stream["type"]
            record["MCP"]=stream["cp"]
            record["HTC"]=self._HTCs[self._materials[i]]
            streamPropertyTable.append(record)
        for record in HIntervalTable:
            hotStreams=record["hotStreams"]
            hotHTCs=[streamPropertyTable[i]["HTC"] for i in hotStreams]
            hotMCPs=[streamPropertyTable[i]["MCP"] for i in hotStreams]
            coldStreams=record["coldStreams"]
            coldHTCs=[streamPropertyTable[i]["HTC"] for i in coldStreams]
            coldMCPs=[streamPropertyTable[i]["MCP"] for i in coldStreams]
            record["hotQi"]=[self._myRound(cp*(record["hotshiftedTs"]-record["hotshiftedTt"])) for cp in hotMCPs]
            record["coldQi"]=[self._myRound(cp*(record["coldshiftedTt"]-record["coldshiftedTs"])) for cp in coldMCPs]
            hotHXA=[]
            coldHXA=[]
            for i,Qi in enumerate(record["hotQi"]):
                hotHXA.append(self._myRound(Qi/record["LMTD"]/hotHTCs[i]*1000))
            for i,Qi in enumerate(record["coldQi"]):
                coldHXA.append(self._myRound(Qi/record["LMTD"]/coldHTCs[i]*1000))
            record["hotHXA"]=hotHXA
            record["coldHXA"]=coldHXA

        totalHXA=0
        for record in HIntervalTable:
            for HXA in record["hotHXA"]:
                totalHXA=totalHXA+HXA
            for HXA in record["coldHXA"]:
                totalHXA=totalHXA+HXA

        return hot_util, cold_util,totalHXA