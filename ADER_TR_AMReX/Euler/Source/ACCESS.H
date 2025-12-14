#include <map>
#include <vector>

#ifndef CLASSDEFS_H_
#define CLASSDEFS_H_

using namespace std;
using namespace amrex;

class AccessVariable
{
public:
	
	std::map<std::string, int> variables;
	
	AccessVariable(std::vector<std::string> const &problem_variables){
		
		int num_vars = problem_variables.size();
	
		for(int n =0; n<num_vars; ++n){
			variables.insert(std::pair<string,int>(problem_variables[n],n));
		}
	
	}
	
	int& operator[](std::string const &var){
		return variables[var];
	}	
	
};	

#endif
