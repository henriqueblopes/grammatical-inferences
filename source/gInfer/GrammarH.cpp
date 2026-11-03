//
// Created by henrique on 18/06/25.
//

#include "GrammarH.h"
#include "Grammar.h"
#include <iostream>
using namespace std;

GrammarH::GrammarH::GrammarH(const vector<std::vector<Symbol::Symbol>> &words, const unordered_map<int, Symbol::Symbol> &mapTerminals) : words(words), map_terminals(mapTerminals) {
    cout <<"Constructor" << endl;
}
void GrammarH::GrammarH::print_grammar() {
    for (int i = 0; i < map_non_terminals.size(); i++) {
        vector<Symbol::Symbol> v_nt;
        v_nt.push_back(map_non_terminals[i]);
        map_rules[v_nt].print_ruleH();
    }
    /*for (auto r: map_rules) {
        r.second.print_ruleH();
    }*/
    cout << endl;
}
void GrammarH::GrammarH::gen_fpta() {
    Symbol::Symbol nI = Symbol::Symbol("#$%", 0, false, false);
    map_non_terminals[0] = nI;
    int nNT = 1;
    vector<Symbol::Symbol> vr;
    vr.push_back(nI);
    unordered_map<vector<Symbol::Symbol>, double, VectorHasher> empty_right_map;
    std::vector<std::pair<std::vector<Symbol::Symbol>,std::pair<double, double>>> empty_right;
    empty_right.push_back(std::pair<std::vector<Symbol::Symbol>,std::pair<double, double>>());
    empty_right[0].first.push_back(Symbol::Symbol("", -1, true, false));
    empty_right_map[empty_right[0].first] = 0;
    RuleH::RuleH r = RuleH::RuleH();
    r.left = vr;
    r.right = empty_right_map;
    map_rules[vr] = r;

    for (const auto& w: words) {
        string s;
        for (auto & i : w) {
            s += "_" + i.name;
            std::vector<std::pair<std::vector<Symbol::Symbol>,std::pair<double, double>>>::iterator itRight;
            bool existRule = false;
            for (auto &rhs: map_rules[vr].right) {
                if (rhs.first[1].name == "#$"+s) {
                    rhs.second += 1.0;
                    existRule = true;
                    nI = rhs.first[1];
                    vr.clear();
                    vr.push_back(nI);
                    break;
                }
            }
            if (!existRule) {
                Symbol::Symbol nt = Symbol::Symbol("#$"+s, nNT, false, false);
                map_non_terminals[nNT] = (nt);
                nNT++;
                std::vector<Symbol::Symbol>right_vec;
                right_vec.push_back(i);
                right_vec.push_back(nt);
                map_rules[vr].right[right_vec] = 1.0;
                //rules[nI.id].right.push_back(right);
                vr.clear();
                vr.push_back(nt);
                r = RuleH::RuleH();
                r.left = vr;
                r.right = empty_right_map;
                map_rules[vr] = r;
                nI = nt;
            }

        }
        bool existRule = false;

        std::vector<std::pair<std::vector<Symbol::Symbol>,std::pair<double, double>>>::iterator itRight;
        if (map_rules[vr].right.find(empty_right[0].first) != map_rules[vr].right.end()) {
            map_rules[vr].right[empty_right[0].first] += 1.0;
            existRule = true;
        }

        if (!existRule) {
            Symbol::Symbol nt = Symbol::Symbol("", -1, true, false);
            map_non_terminals[nt.id] = nt;
            std::pair<std::vector<Symbol::Symbol>,std::pair<double, double>> right;
            right.first.push_back(nt);
            right.second.first = 1.0;
            map_rules[vr].right[right.first] = 1.0;

        }
        nI = map_non_terminals[0];
        vr.clear();
        vr.push_back(nI);
        print_grammar();
    }
    print_grammar();
}
