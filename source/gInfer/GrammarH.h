//
// Created by henrique on 19/04/25.
//

#ifndef GRAMMATICAL_INFERENCES_GRAMMARH_H
#define GRAMMATICAL_INFERENCES_GRAMMARH_H
#include "RuleH.h"
#include "Symbol.h"
#include <unordered_map>
#include <vector>
namespace GrammarH {
    class GrammarH {
    public:
        GrammarH(const std::vector<std::vector<Symbol::Symbol>> &words, const std::unordered_map<int, Symbol::Symbol> &mapTerminals);

    public:
        std::unordered_map<std::vector<Symbol::Symbol>,RuleH::RuleH, VectorHasher> map_rules;
        std::unordered_map<int,Symbol::Symbol> map_terminals;
        std::unordered_map<int,Symbol::Symbol> map_non_terminals;
        std::vector<std::vector<Symbol::Symbol>> words;
        void print_grammar();
        void gen_fpta();
    };
}
#endif//GRAMMATICAL_INFERENCES_GRAMMARH_H
