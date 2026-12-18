#pragma once
#include <string>
struct Costs{int x,o,e,o2,e2; bool dual() const{return e2>0;}};
struct Result{int score; std::string ops;};
