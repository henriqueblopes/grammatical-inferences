//
// Created by henrique on 19/04/25.
//


#include "RuleH.h"
#include <iostream>
using namespace std;


//RuleH::RuleH::RuleH() : left(left), right(right) {}
void RuleH::RuleH::print_ruleH() {
    for (const auto& s : left) {
        cout << s.name << " ";
    }
    cout << "-> ";
    for (const auto& rhs: right) {
        for (const auto& s: rhs.first) {
            cout << s.name << " ";
        }
        cout << " P: " << rhs.second << " | ";
    }
    cout << endl;

}
RuleH::RuleH::RuleH() {}
