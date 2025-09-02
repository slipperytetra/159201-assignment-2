#include <algorithm>
#include "fuzzylogic.h"
#include <fstream>

/////////////////////////////////////////////////////////////////

//Initialise Fuzzy Rules

void initFuzzyRules(fuzzy_system_rec *fl)
{
   const int num_rules = 25;
   fl->no_of_rules = 2 * num_rules;
   fl->rules = new rule[fl->no_of_rules];

   const int input_sets[5] = {in_nl, in_ns, in_ze, in_ps, in_pl};
   const int output_sets[5] = {out_nl, out_nm, out_ze, out_pm, out_pvl};

   for (int i = 0; i < num_rules; i++)
   {
      fl->rules[i].inp_index[0] = 0;
      fl->rules[i].inp_index[1] = 1;
      fl->rules[i].inp_fuzzy_set[0] = input_sets[i / 5];
      fl->rules[i].inp_fuzzy_set[1] = input_sets[i % 5];

      fl->rules[i].out_fuzzy_set = output_sets[i / 5];
   }

   for (int i = 0; i < num_rules; i++)
   {
      fl->rules[i + num_rules].inp_index[0] = 2;
      fl->rules[i + num_rules].inp_index[1] = 3;
      fl->rules[i + num_rules].inp_fuzzy_set[0] = input_sets[i / 5];
      fl->rules[i + num_rules].inp_fuzzy_set[1] = input_sets[i % 5];

      fl->rules[i + num_rules].out_fuzzy_set = output_sets[i / 5];
   }
}


void initMembershipFunctions(fuzzy_system_rec *fl)
{

   fl->inp_mem_fns[in_theta][in_nl] = init_trapz(-4.0, -3.5, -3.0, -2.0, left_trapezoid);
   fl->inp_mem_fns[in_theta][in_ns] = init_trapz(-3.0, -2.0, -1.0, 0.0, regular_trapezoid);
   fl->inp_mem_fns[in_theta][in_ze] = init_trapz(-1.0, -0.5, 0.5, 1.0, regular_trapezoid);
   fl->inp_mem_fns[in_theta][in_ps] = init_trapz(0.0, 1.0, 2.0, 3.0, right_trapezoid);
   fl->inp_mem_fns[in_theta][in_pl] = init_trapz(2.0, 3.0, 3.5, 4.0, right_trapezoid);

   fl->inp_mem_fns[in_theta_dot][in_nl] = init_trapz(-4.0, -3.5, -3.0, -3.0, left_trapezoid);
   fl->inp_mem_fns[in_theta_dot][in_ns] = init_trapz(-3.0, -2.0, -1.0, -1.0, regular_trapezoid);
   fl->inp_mem_fns[in_theta_dot][in_ze] = init_trapz(-1.0, -0.5, 0.5, 0.5, regular_trapezoid);
   fl->inp_mem_fns[in_theta_dot][in_ps] = init_trapz(0.5, 1.0, 2.0, 2.0, right_trapezoid);
   fl->inp_mem_fns[in_theta_dot][in_pl] = init_trapz(2.0, 3.0, 3.5, 4.0, right_trapezoid);

   fl->inp_mem_fns[in_x][in_nl] = init_trapz(-5.0, -3.75, -3.75, -2.5, left_trapezoid);
   fl->inp_mem_fns[in_x][in_ns] = init_trapz(-3.0, -2.0, -2.0, -1.0, regular_trapezoid);
   fl->inp_mem_fns[in_x][in_ze] = init_trapz(-1.5, 0.0, 0.0, 1.5, regular_trapezoid);
   fl->inp_mem_fns[in_x][in_ps] = init_trapz(1.0, 2.0, 2.0, 3.0, regular_trapezoid);
   fl->inp_mem_fns[in_x][in_pl] = init_trapz(2.5, 3.75, 3.75, 5.0, right_trapezoid);

/* OLD
   fl->inp_mem_fns[in_x][in_nl] = init_trapz(-5.0, -4.5, -4.5, -4.0, left_trapezoid);
   fl->inp_mem_fns[in_x][in_ns] = init_trapz(-2.0, -1.5, -1.5, -1.0, regular_trapezoid);
   fl->inp_mem_fns[in_x][in_ze] = init_trapz(-0.5, 0.0, 0.0, 0.5, regular_trapezoid);
   fl->inp_mem_fns[in_x][in_ps] = init_trapz(0.5, 1.0, 1.0, 1.5, regular_trapezoid);
   fl->inp_mem_fns[in_x][in_pl] = init_trapz(1.5, 2.0, 2.0, 2.5, right_trapezoid);*/

   fl->inp_mem_fns[in_x_dot][in_nl] = init_trapz(-5.0, -4.0, -4.0, -3.0, left_trapezoid);
   fl->inp_mem_fns[in_x_dot][in_ns] = init_trapz(-3.0, -2.0, -2.0, -1.0, regular_trapezoid);
   fl->inp_mem_fns[in_x_dot][in_ze] = init_trapz(-1.0, -0.5, 0.5, 0.5, regular_trapezoid);
   fl->inp_mem_fns[in_x_dot][in_ps] = init_trapz(0.5, 1.0, 1.0, 2.0, regular_trapezoid);
   fl->inp_mem_fns[in_x_dot][in_pl] = init_trapz(2.0, 3.0, 3.0, 4.0, right_trapezoid);
}

void initFuzzySystem (fuzzy_system_rec *fl) {

   //Note: The settings of these parameters will depend upon your fuzzy system design
   fl->no_of_inputs = 2;  /* Inputs are handled 2 at a time only */
   fl->no_of_rules = 50;
   fl->no_of_inp_regions = 5;
   fl->no_of_outputs = 9;
	
   coefficient_A=9.0;
   coefficient_B=1.0;
   coefficient_C=2.0;
   coefficient_D=1.0;

   /* OLD
   coefficient_A=7.0;
   coefficient_B=4;
   coefficient_C=10.0;
   coefficient_D=0.5;*/
	
	 fl->output_values [out_nvl] = -50;
	 fl->output_values [out_nl] = -30;
	 fl->output_values [out_nm] = -15.0;
	 fl->output_values [out_ns] = -5.0;
	 fl->output_values [out_ps] = 5;
	 fl->output_values [out_pm] = 15.0;
	 fl->output_values [out_pl] = 30.0;
	 fl->output_values [out_pvl] = 50.0;   
   

   fl->rules = (rule *) malloc ((size_t)(fl->no_of_rules*sizeof(rule)));
   initFuzzyRules(fl); //user defined
   initMembershipFunctions(fl); //user defined
   return;
}

//////////////////////////////////////////////////////////////////////////////

trapezoid init_trapz (float x1,float x2,float x3,float x4, trapz_type typ) {
   
   trapezoid trz;
   trz.a = x1;
   trz.b = x2;
   trz.c = x3;
   trz.d = x4;
   trz.tp = typ;
   switch (trz.tp) {
      
      case regular_trapezoid:
             trz.l_slope = 1.0/(trz.b - trz.a);
             trz.r_slope = 1.0/(trz.c - trz.d);
             break;
    
      case left_trapezoid: //2024, corrected version - to match variables used in the lectures - (c, d) instead of (a,b)
             trz.r_slope = 1.0/(trz.c - trz.d);
             trz.l_slope = 0.0;
             break;
    
      case right_trapezoid:
             trz.l_slope = 1.0/(trz.b - trz.a);
             trz.r_slope = 0.0;
             break;
   }  /* end switch  */
   
   return trz;
}  /* end function */

//////////////////////////////////////////////////////////////////////////////


//////////////////////////////////////////////////////////////////////////////
float trapz (float x, trapezoid trz) {
   switch (trz.tp) {
       
      case left_trapezoid: //2024, corrected version - to match variables used in the lectures - (c, d) instead of (a,b)
             if (x <= trz.c)
                return 1.0;
             if (x >= trz.d)
                return 0.0;
             /* c < x < d */
             return trz.r_slope * (x - trz.d);
     
     
      case right_trapezoid:
             if (x <= trz.a)
                return 0.0;
             if (x >= trz.b)
                return 1.0;
             /* a < x < b */
             return trz.l_slope * (x - trz.a);
     
      case regular_trapezoid:
             if ((x <= trz.a) || (x >= trz.d))
                return 0.0;
             if ((x >= trz.b) && (x <= trz.c))
                return 1.0;
             if ((x >= trz.a) && (x <= trz.b))
                return trz.l_slope * (x - trz.a);
             if ((x >= trz.c) && (x <= trz.d))
                return  trz.r_slope * (x - trz.d);
                
     }  /* End switch  */
     
   return 0.0;  /* should not get to this point */
}  /* End function */

//////////////////////////////////////////////////////////////////////////////
float min_of(float values[],int no_of_inps) {
   int i;
   float val;
   val = values [0];
   for (i = 1;i < no_of_inps;i++) {
       if (values[i] < val)
	  val = values [i];
   }
   return val;
}



//////////////////////////////////////////////////////////////////////////////
float fuzzy_system(float inputs[], fuzzy_system_rec fz)
{
   short indx, fuzzy_set;
   float sum1 = 0.0, sum2 = 0.0, sum_weight;
   float m_values[MAX_NO_OF_INPUTS];

   std::ofstream log_file("fuzzy_log.txt");

   if (!log_file) {
      std::cerr << "Error: cannot open log file" << std::endl;
      return 0.0;
   }

   log_file << "Input: ";
   for (int k = 0; k < fz.no_of_inputs; ++k) {
      log_file << inputs[k] << " ";
   }

   log_file << std::endl;

   int i, j;
   for (i = 0; i < fz.no_of_rules; i++) {
      for (j = 0; j < fz.no_of_inputs; j++) {
         indx = fz.rules[i].inp_index[j];
         fuzzy_set = fz.rules[i].inp_fuzzy_set[j];
         m_values[j] = trapz(inputs[indx], fz.inp_mem_fns[indx][fuzzy_set]);

         log_file << "Membership value for Input " << indx << " F-Set " << fuzzy_set << ": " << m_values[j] << std::endl;
      }

      log_file << "m_values for Rule " << i << ": ";
      for (int k = 0; k < fz.no_of_inputs; ++k) {
         log_file << m_values[k] << " ";
      }

      sum_weight = min_of(m_values, fz.no_of_inputs);
      sum1 += sum_weight * fz.output_values[fz.rules[i].out_fuzzy_set];
      sum2 += sum_weight;
   }

   if (fabs(sum2) < TOO_SMALL) {
      log_file << "\r\nFLPRCS Error: sum2 in fuzzy_system is 0" << std::endl;
      log_file.close();
      return 0.0;
   }

   float crisp_out = defuzzify(fz, sum1, sum2);

   log_file.close();
   return crisp_out;
}

float defuzzify(fuzzy_system_rec fz, float sum1, float sum2)
{
   float crisp_output = sum1 / sum2;
   return crisp_output;
}  /* end fuzzy_system  */

//////////////////////////////////////////////////////////////////////////////
void free_fuzzy_rules (fuzzy_system_rec *fz) {
   if (fz->allocated){
	   free (fz->rules);
	}
	
   fz->allocated = false;
   return;
}

