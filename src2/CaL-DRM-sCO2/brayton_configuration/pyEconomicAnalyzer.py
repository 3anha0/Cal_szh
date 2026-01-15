import math
import json
import numpy as np
import CoolProp.CoolProp as CP
from scipy import optimize


class Wulumuqi_project(object):
    def __init__(self,economic_inputs) -> None:
        self.investment_cost=120*596.2/541.7 #百万人民币，2020
        self.operation_labour_cost_indictor=economic_inputs["operation_labour_cost_indictor"] 
        # self.maintain_cost_indictor=economic_inputs["maintain_cost_indictor"]
        self.maintain_cost_indictor=0.025 ## hardcode, not different from the CaL project
        self._electric_price=economic_inputs["elec_price"] #RMB/kWh
        # self._operation_hours=economic_inputs["operation_hours"]
        self._operation_hours=3435
        self.electricity=5489*1e4 #kWh
        self.electric_cost=self.electricity*self._electric_price/1e6 
        self.operation_cost=(self.operation_labour_cost_indictor+self.maintain_cost_indictor)*self.investment_cost\
            +self.electric_cost
        self.energy_efficiency=0.97

class economic_analyzer(object):
    def __init__(self,economic_inputs) -> None:
        self._discount_ratio=economic_inputs["discount_ratio"]
        self._annular_operation_hours=economic_inputs["operation_hours"]
        self._operation_years=economic_inputs["operational_years"]
        self._H2_price=economic_inputs["H2_price"]
        self._CH4_price=economic_inputs["CH4_price"]
        self._CO2_capture_price=economic_inputs["CO2_capture_price"]
        self._co_price = economic_inputs["CO_price"] 
        self._h2o_price = economic_inputs["H2O_price"]           
        
        self._p2=Wulumuqi_project(economic_inputs)

    def analyze(self,plant_results):
        results={}
        electricity1=plant_results["metrics"]["energy"]["E_input"] #W
        electricity2=self._p2.electricity*1e3/self._p2._operation_hours/15.5e6*plant_results["metrics"]["energy"]["E_output"] #W
        mass_rate_CO2=plant_results["plant"]["carb"]["m_co2_capture"]
        specific_capture_energy=(electricity1-electricity2)/mass_rate_CO2 #J/kg
        results["specific_capture_energy"]=specific_capture_energy/1e3 #MJ/t

        mass_rate_H2_out = plant_results["plant"]["calc"]["mass_H2_out"]
        mass_rate_co_out = plant_results["plant"]["calc"]["mass_co_out"]
        d_co_out = CP.PropsSI('D', 'P', 101325, 'T', 35+273.15, 'CO')
        V_co_out = mass_rate_co_out/d_co_out   

        annular_CO2_revenue = mass_rate_CO2/1000*self._CO2_capture_price*self._annular_operation_hours*3600/1e6  #每年捕集二氧化碳收益
        annular_H2_revenue = mass_rate_H2_out*self._H2_price*self._annular_operation_hours*3600/1e6  #每年氢气收益
        annular_CO_revenue = V_co_out*self._co_price*self._annular_operation_hours*3600/1e6  #每年CO收益

        investment_cost=plant_results["metrics"]["economic"]["construction"]["total as-spent"]
        investment_cost=investment_cost
        annular_cost=plant_results["metrics"]["economic"]["operation"]["total as-spent"]
        operation_revenue = annular_CO2_revenue+annular_H2_revenue
        operation_cost = annular_cost-operation_revenue
        results["investment_cost"] = investment_cost
        results["operation_cost"] = operation_cost
        results["annular_H2_revenue"] = annular_H2_revenue
        results["annular_CO2_revenue"] = annular_CO2_revenue
        annular_electricity=plant_results["metrics"]["energy"]["E_output"]*self._annular_operation_hours*3600 #J
        LCOE=self.LCOE(investment_cost,operation_cost,self._discount_ratio,self._operation_years,annular_electricity)
        results["LCOE"]=LCOE #RMB/kWh

        investment_cost2=self._p2.investment_cost
        operation_cost2=self._p2.operation_cost
        annular_electricity2=15.5e6*self._p2._operation_hours*3600 #J
        LCOE2=self.LCOE(investment_cost2,operation_cost2,self._discount_ratio,self._operation_years,annular_electricity2)
        results["LCOE2"]=LCOE2 #RMB/kWh

        annular_elec_revenue = LCOE*annular_electricity/3.6e6
        results["annular_revenue"] = annular_elec_revenue
        irr = optimize.fsolve(self.IRR, 0.01, args=(investment_cost,operation_cost,self._operation_years,results["annular_revenue"]))    #内部收益率
        results["IRR"] = irr[0]
        results["cost_per_MW_heat"] = results["investment_cost"]*100/(plant_results["plant"]["carb"]["Q_heat"]/1e6)  # 万元/MW
        results["cost_per_MW_elec"] = results["investment_cost"]*100/(plant_results["metrics"]["energy"]["E_input"]/1e6)  # 万元/MW
        return results
    
    def analyze1(self,plant_results):
        results={}
        electricity1=plant_results["metrics"]["energy"]["E_input"] #W
        electricity2=self._p2.electricity*1e3/self._p2._operation_hours/15.5e6*plant_results["metrics"]["energy"]["E_output"] #W
        mass_rate_CO2=plant_results["plant"]["carb"]["m_co2_capture"]
        specific_capture_energy=(electricity1-electricity2)/mass_rate_CO2 #J/kg
        results["specific_capture_energy"]=specific_capture_energy/1e3 #MJ/t

        mass_rate_H2_out = plant_results["plant"]["calc"]["mass_H2_out"]
        mass_rate_co_out = plant_results["plant"]["calc"]["mass_co_out"]
        d_co_out = CP.PropsSI('D', 'P', 101325, 'T', 35+273.15, 'CO')
        V_co_out = mass_rate_co_out/d_co_out   

        annular_CO2_revenue = mass_rate_CO2/1000*self._CO2_capture_price*self._annular_operation_hours*3600/1e6  #每年捕集二氧化碳收益
        annular_H2_revenue = mass_rate_H2_out*self._H2_price*self._annular_operation_hours*3600/1e6  #每年氢气收益
        annular_CO_revenue = V_co_out*self._co_price*self._annular_operation_hours*3600/1e6  #每年CO收益

        investment_cost=plant_results["metrics"]["economic"]["construction"]["total as-spent"]
        investment_cost=investment_cost
        annular_cost=plant_results["metrics"]["economic"]["operation"]["total as-spent"]
        operation_revenue = annular_CO2_revenue+annular_H2_revenue
        operation_cost = annular_cost-annular_H2_revenue
        results["investment_cost"] = investment_cost
        results["operation_cost"] = operation_cost
        results["annular_H2_revenue"] = annular_H2_revenue
        results["annular_CO2_revenue"] = annular_CO2_revenue
        annular_electricity=plant_results["metrics"]["energy"]["E_output"]*self._annular_operation_hours*3600 #J
        LCOE=self.LCOE(investment_cost,operation_cost,self._discount_ratio,self._operation_years,annular_electricity)
        results["LCOE"]=LCOE #RMB/kWh

        investment_cost2=self._p2.investment_cost
        operation_cost2=self._p2.operation_cost
        annular_electricity2=15.5e6*self._p2._operation_hours*3600 #J
        LCOE2=self.LCOE(investment_cost2,operation_cost2,self._discount_ratio,self._operation_years,annular_electricity2)
        results["LCOE2"]=LCOE2 #RMB/kWh

        annular_elec_revenue = LCOE*annular_electricity/3.6e6
        results["annular_revenue"] = annular_elec_revenue+annular_CO2_revenue*1e6
        irr = optimize.fsolve(self.IRR, 0.01, args=(investment_cost,operation_cost,self._operation_years,results["annular_revenue"]))     #内部收益率
        results["IRR"] = irr[0]

        results["cost_per_MW_heat"] = results["investment_cost"]*100/(plant_results["plant"]["carb"]["Q_heat"]/1e6)  # 万元/MW
        results["cost_per_MW_elec"] = results["investment_cost"]*100/(plant_results["metrics"]["energy"]["E_input"]/1e6)  # 万元/MW
        return results
    
    #investment_cost 百万元
    #operation_cost 百万元
    #annular_electricity J
    def LCOE(self,investment_cost,operation_cost,discount_rate,operation_year,annular_electricity):
        total_cost=investment_cost*1e6
        total_electricity=0
        for n in np.arange(1,operation_year+1):
            total_cost=total_cost+operation_cost*1e6/math.pow(1+discount_rate,n)
            total_electricity=total_electricity+annular_electricity/3.6e6/math.pow(1+discount_rate,n)
        lcoe=total_cost/total_electricity #yuan/kWh
        return lcoe
    
    def IRR(self, irr,  investment_cost,operation_cost,operation_year,annular_revenue):
        npv = -investment_cost*1e6
        for n in np.arange(1,operation_year+1):
            npv = npv + (annular_revenue-operation_cost*1e6)/math.pow(1+irr,n)
        return npv


if __name__=="__main__":
    economic_inputs={}
    economic_inputs["elec_price"]=0.165 #元/千瓦时
    economic_inputs["operation_hours"]=3435 # hours
    economic_inputs["discount_ratio"]=6/100 #8%
    economic_inputs["operational_years"]=30
    economic_inputs["operation_labour_cost_indictor"]=0.006
    economic_inputs["maintain_cost_indictor"]=0.0125
    economic_inputs["H2_price"] = 16  #yuan/kg
    economic_inputs["CH4_price"] = 4  #yuan/kg
    economic_inputs["CO2_capture_price"] = 200 # CO2捕集成本  元/吨
    economic_inputs["CO_price"] = 0.3  #yuan/kg
    economic_inputs["H2O_price"] = 3   #yuan/t

    plant_results = {}  
    plant_results["metrics"] = {}  
    plant_results["metrics"]["energy"] = {}  
    plant_results["metrics"]["energy"]["E_input"] = 47368055.839342766
    plant_results["metrics"]["energy"]["E_output"] = 21279047.568857457

    plant_results["metrics"]["economic"] = {}  
    plant_results["metrics"]["economic"]["construction"] = {}  
    plant_results["metrics"]["economic"]["operation"] = {}  
    plant_results["metrics"]["economic"]["construction"]["total as-spent"] = 402.657061869624
    plant_results["metrics"]["economic"]["operation"]["total as-spent"] = 322.96358321279246

    plant_results["plant"] = {}  
    plant_results["plant"]["carb"] = {}  
    plant_results["plant"]["carb"]["m_co2_capture"] = 10.548343530303685
    plant_results["plant"]["calc"] = {}  
    plant_results["plant"]["calc"]["mass_H2_out"] = 0.9589403209366988
    plant_results["plant"]["calc"]["mass_co_out"] = 6.712582246556892
    plant_results["plant"]["calc"]["mass_h2o_out"] = 4.3152314442151445

    comparer=economic_analyzer(economic_inputs)
    results=comparer.analyze(plant_results)
    print(results)
        


        
