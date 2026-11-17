//
// Created by henrique on 04/05/2020.
//

#include "InputWords.h"
#include <algorithm>
#include <map>
#include <string>


InputWords::InputWords(bool timed, int n) : timed(timed), n_terminals(n) {}

void InputWords::read_words_scicluna() {
    fs::path p = fs::current_path().parent_path();
    vector<vector<Symbol::Symbol>> input_words_entire;
    fs::path p1 = (p /= "resources/ICGI2014-Dataset//Samples/NL8_Sample_Full.txt");
    std::ifstream ifs (p1, std::ifstream::in);
    ofstream ofs, ofsmap;
    ofs.open ("NL8_Sample_Full.txt");
    ofsmap.open("NL8_Sample_Full_map.txt");
    map<string, int> map_char_symbol;
    int i = 0;
    int j=-1;
    int k = 0;
    while (ifs.good()) {
        j++;
        string s;
        getline(ifs,s);
        vector<Symbol::Symbol> word;
        while (s.find(" ") != string::npos) {
            int next_bar = s.find(" ");
            string s2 = s.substr(0,next_bar);
            s = s.substr(next_bar+1, string::npos);
            if (map_char_symbol.find(s2) == map_char_symbol.end()) {
                map_char_symbol[s2] = i;
                i++;
            }
            word.emplace_back(Symbol::Symbol(to_string(map_char_symbol[s2]), map_char_symbol[s2], true, false));
            k++;
        }
        if (!s.empty()) {
            int next_bar = s.find(" ");
            string s2 = s.substr(0,next_bar);
            if (map_char_symbol.find(s2) == map_char_symbol.end()) {
                map_char_symbol[s2] = i;
                i++;
            }
            word.emplace_back(Symbol::Symbol(to_string(map_char_symbol[s2]), map_char_symbol[s2], true, false));
            k++;
            ofs << k;
            for (auto sy: word) {
                ofs << " " << sy.name;
            }
            ofs << endl;
            k = 0;
        }
    }
    ofs << j << " " << i;
    ofs.close();
    for (auto a: map_char_symbol) {
        ofsmap << a.first << " " << a.second << endl;
    }
    ofsmap.close();
}

void InputWords::read_words_open_jdk_parser() {
    fs::path p = fs::current_path().parent_path();
    vector<vector<Symbol::Symbol>> input_words_entire;
    fs::path p1 = (p /= "resources/url_data_openjdkparser/url_data_pos.txt");
    std::ifstream ifs (p1, std::ifstream::in);
    ofstream ofs, ofsmap;
    ofs.open ("openjdkparserpos");
    ofsmap.open("openjdkparserposmap.txt");
    map<char, int> map_char_symbol;
    int i = 0;
    int j=0;
    while (ifs.good()) {
        j++;
        string s;
        getline(ifs,s);
        vector<Symbol::Symbol> word;
        ofs << s.size();
        for (auto c: s) {
            if (map_char_symbol.find(c) == map_char_symbol.end()) {
                map_char_symbol[c] = i;
                i++;
            }
            ofs << " " << map_char_symbol[c];
        }
        ofs << endl;
    }
    ofs << j << " " << i;
    ofs.close();
    for (auto a: map_char_symbol) {
        ofsmap << a.first << " " << a.second << endl;
    }
    ofsmap.close();
}


void InputWords::read_words(bool is_entire_music) {
    fs::path p = fs::current_path().parent_path();
    vector<vector<Symbol::Symbol>> input_words_entire;
    fs::path p1 = (p /= "resources/McGill-Billboard");
    for(auto& pl: fs::recursive_directory_iterator(p1)) {
        if (!fs::is_directory(pl)) {
            //std::cout << p.path() << '\n';
            convert_file_to_word(pl.path(), 7);
            if (is_entire_music) {
                vector<Symbol::Symbol> entire_word;
                for (auto w: input_words)
                    entire_word.insert(entire_word.end(), w.begin(), w.end());
                input_words_entire.push_back(entire_word);
                input_words.clear();
            }
        }
    }
    if (is_entire_music)
        input_words = input_words_entire;
    cout << "nSequences: " << input_words.size() << endl;
}

//TODO Ver como Tratar o acorde N
void InputWords::convert_file_to_word(const fs::path& path, unsigned long minSize) {
    string targeTone = "C";
    std::ifstream ifs (path, std::ifstream::in);
    string s;
    getline(ifs,s);
    vector<Symbol::Symbol> timedWord;
    vector<Symbol::Symbol> noTimedWord;
    vector<Symbol::Symbol> timedChordLine;
    vector<Symbol::Symbol> noTimedChordLine;
    int beat = 0 ;
    string tone;
    tone = "";
    while (ifs.good()) {
        //std::cout << s << endl;
        size_t tokenPos = s.find("metre: ");
        if (tokenPos != string::npos) {
            beat = stoi(s.substr(tokenPos+7, s.find('/') - (tokenPos+7)));
            //cout << "nBeats:" << beat << endl;
        }
        tokenPos = s.find("tonic: ");
        if (tokenPos != string::npos) {
            if (!noTimedWord.empty()) {
                if (noTimedWord.size() >= minSize) {
                    transpose_to(tone, targeTone, noTimedWord);
                    transpose_to(tone, targeTone, timedWord);
                    if(timed)
                        input_words.push_back(timedWord);
                    else input_words.push_back(noTimedWord);
                }
                noTimedWord.clear();
                timedWord.clear();
            }
            tone = s.substr(tokenPos+7, s.size() - (tokenPos+7));
//            cout << "Tone:" << tone << endl;
        }
        if (!tone.empty()) {
            size_t initPipe = s.find('|');
            if (initPipe != string::npos) {
                size_t comma = s.find(',');
                comma = s.find(',',comma+1);
                if (comma != string::npos) {
                    if (comma < initPipe) {
                        if (!noTimedWord.empty()) {
                            if (noTimedWord.size() >= minSize) {
                                transpose_to(tone, targeTone, noTimedWord);
                                transpose_to(tone, targeTone, timedWord);
                                if(timed)
                                    input_words.push_back(timedWord);
                                else input_words.push_back(noTimedWord);
                            }
                            noTimedWord.clear();
                            timedWord.clear();
                        }

                    }
                }
                while (initPipe != string::npos) {
                    size_t nextPipe = s.find('|', initPipe+1);
                    if (nextPipe == string::npos && initPipe != string::npos && initPipe+1 < s.size()) {
                        if (s.substr(initPipe+2,initPipe+3 - (initPipe+2)) == "x") {
                            int times = stoi(s.substr(initPipe+3, 1));
                            vector<Symbol::Symbol> aux = noTimedChordLine;
                            vector<Symbol::Symbol> aux2 = timedChordLine;
                            for (int i = 0; i < times; i++) {
                                noTimedChordLine.insert(noTimedChordLine.end(), aux.begin(), aux.end());
                                timedChordLine.insert(timedChordLine.end(), aux2.begin(), aux2.end());
                            }
                        }
                    }

                    size_t initBlank = s.find(' ', initPipe+1);
                    int chordAmanout = 0;
                    int tempBeat = beat;
                    vector<Symbol::Symbol> chords;
                    vector<Symbol::Symbol> timedChords;
                    string currentSymbol;
                    string currentChord;
                    if(initBlank != string::npos && nextPipe != string::npos) {
                        while (initBlank+1 < nextPipe) {
                            size_t nextBlank = s.find(' ', initBlank+1);
                            currentSymbol = s.substr(initBlank+1, nextBlank - (initBlank+1));
                            if (currentSymbol == ".") {
                                chordAmanout++;
                                timedChords.emplace_back(currentChord, 0, true, false);
                            }
                            else if(currentSymbol.substr(0,1) == "(")
                                tempBeat = stoi(s.substr(initPipe+3, s.find('/') - (initPipe+3)));
                            else if (currentSymbol != "|"){
                                chordAmanout++;
                                currentChord = currentSymbol;
                                if (currentSymbol.empty())
                                    cout << "some error" << endl;
                                chords.emplace_back(currentSymbol, 0, true, false);
                                timedChords.emplace_back(currentSymbol, 0, true, false);
                            }
                            initBlank = nextBlank;
                        }
                        vector<Symbol::Symbol>::iterator itTimedChords;
                        for (itTimedChords = timedChords.begin(); itTimedChords != timedChords.end(); itTimedChords++)
                            for (int i = 0; i < tempBeat/chordAmanout; i++)
                                timedChordLine.push_back((*itTimedChords));
                        noTimedChordLine.insert(noTimedChordLine.end(), chords.begin(), chords.end());
                    }
                    initPipe = nextPipe;
                }
            }
        }
        if (s.find("end") != string::npos) {
            if (!noTimedWord.empty()) {
                if (noTimedWord.size() >= minSize) {
                    transpose_to(tone, targeTone, noTimedWord);
                    transpose_to(tone, targeTone, timedWord);
                    if(timed)
                        input_words.push_back(timedWord);
                    else input_words.push_back(noTimedWord);
                }
                noTimedWord.clear();
                timedWord.clear();
            }
        }
        noTimedWord.insert(noTimedWord.end(), noTimedChordLine.begin(), noTimedChordLine.end());
        timedWord.insert(timedWord.end(), timedChordLine.begin(), timedChordLine.end());
        noTimedChordLine.clear();
        timedChordLine.clear();
        getline(ifs,s);
    }
    ifs.close();
}

void InputWords::transpose_to(const string& actual_tone, const string& target_tone, vector<Symbol::Symbol> & word) {

    string aux_actual_tone = actual_tone;
    if (actual_tone.find(':') != string::npos)
        aux_actual_tone = actual_tone.substr(0, actual_tone.find(':'));

    std::vector<string> tones = {"C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"};
    std::vector<string> tonesS = {"C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"};
    while (tones[0] != target_tone)
        rotate(tones.begin(), tones.begin()+1, tones.end());
    int posTone = 0;
    for (unsigned long i = 0; i< tones.size(); i++) {
        if (tones[i] == aux_actual_tone || tonesS[i] == aux_actual_tone) {
            posTone = (int) (tones.size() - i);
            break;
        }
    }
    for (auto & j : word) {
        for (unsigned long i = 0; i < tones.size(); i ++) {
            if (j.name.substr(1,1) != "b"  && j.name.substr(1,1) != "#") {
                if (j.name.substr(0,1) == tones[i])     {
                    j.name = tones[(i+posTone)%tones.size()] + j.name.substr(1,j.name.size()-1);
                    break;
                }
            }
            else if (j.name.substr(0,2) == tones[i] || j.name.substr(0,2) == tonesS[i]) {
                string aux = tones[(i+posTone)%tones.size()] + j.name.substr(2,j.name.size()-2);
                j.name = tones[(i+posTone)%tones.size()] + j.name.substr(2,j.name.size()-2);
                break;
            }
        }

    }
}

void InputWords::count_chords() {
    for (const vector<Symbol::Symbol>& w: input_words) {
        for (const Symbol::Symbol& s: w) {
            if (chord_counts.find(s.name) == chord_counts.end())
                chord_counts[s.name] = 1;
            else
                chord_counts[s.name]++;
        }
    }
}

vector<Symbol::Symbol> InputWords::generate_terminals(std::unordered_map<string, int> counted_chords) {
    //count_chords();
    vector<Symbol::Symbol> terminals;
    pair<string,int> maxChord;
    int i =0;
    if (counted_chords.size() < n_terminals)
        n_terminals = counted_chords.size();
    while (i < n_terminals - 1) {
        maxChord = make_pair("", 0);
        for (const auto& a: counted_chords) {
            if(a.second > maxChord.second)
                maxChord = a;
        }
        Symbol::Symbol aux = Symbol::Symbol(maxChord.first, i, true, false);
        terminals.push_back(aux);
        chord_map[aux.name] = aux;
        counted_chords.erase(maxChord.first);
        i++;
    }
    Symbol::Symbol aux = Symbol::Symbol("Other", n_terminals - 1, true, false);
    terminals.push_back(aux);
    chord_map["Other"] = aux;
    trunc_chord_words();
    return terminals;
}

void InputWords::trunc_chord_words() {
    for (auto & inputWord : input_words) {
        for (auto & itS : inputWord) {
            if (chord_map.find(itS.name) == chord_map.end()) {
                itS = chord_map["Other"];
            } else {
                itS = chord_map[itS.name];
            }
        }
    }
}



void InputWords::check_empty_string(const string& path) {
    for (const auto& w: input_words) {
        for (const auto& s: w) {
            if (s.name.empty()) {
                cout <<" some error in " << path << endl;
                break;
            }
        }
    }
}

void InputWords::print_word_sizes() {
    double sum = 0.0;
    size_t max = 0;
    for (const auto& w: input_words) {
        //cout << "Size:  " << w.size() << endl;
        sum += w.size();
        if (w.size() > max)
            max = w.size();
    }
    cout << "MaxSize: " << max << " MeanSize: " << sum / input_words.size() << endl;
}

void InputWords::select_training_words(int n_shares_or_amount, bool by_share) {
    if (by_share)
        n_test_shares = n_shares_or_amount;
    else
        n_test_shares = ((int) input_words.size()) / n_shares_or_amount;
    actual_share = 0;
    //std::random_shuffle ( input_words.begin(), input_words.end());
    int tAmount = (int) input_words.size() / n_test_shares;
    vector<vector<Symbol::Symbol>> tWords;
    for (int i = 0; i< tAmount; i++) {
        test_words.push_back(input_words[0]);
        input_words.erase(input_words.begin());
    }
}

bool InputWords::next_share_training_words() {
    actual_share++;
    if (actual_share >= n_test_shares)
        return false;
    input_words.insert(input_words.end(), test_words.begin(), test_words.end());
    test_words.clear();
    int tAmount = (int) input_words.size() / n_test_shares;
    for (int i = 0; i< tAmount; i++) {
        test_words.push_back(input_words[0]);
        input_words.erase(input_words.begin());
    }
    return true;
}

void InputWords::iterate_chords() {
    /*string minor = "101101011010";
    string major = "101011010100";*/
    string chordNotes = "000000000000";
    count_chords();
    std::unordered_map<string, int>::iterator chordCountsIt;
    size_t tokenPos;
    string tone;
    string mode;
    string bass;
    string addition;
    for (chordCountsIt = chord_counts.begin(); chordCountsIt != chord_counts.end(); chordCountsIt++) {
        tone = mode = bass = addition = "";
        //cout << (*chordCountsIt).first << endl;
        if ((*chordCountsIt).first !="N" && (*chordCountsIt).first !="&pause" && (*chordCountsIt).first !="*") {
            tokenPos = (*chordCountsIt).first.find(":");
            tone = (*chordCountsIt).first.substr(0, tokenPos);
            tokenPos = (*chordCountsIt).first.find("(");
            if (tokenPos == string::npos) {
                tokenPos = (*chordCountsIt).first.find("/");
                if (tokenPos == string::npos) {
                    mode = (*chordCountsIt).first.substr(tone.size()+1, (*chordCountsIt).first.size()-tone.size()-1);
                }
                else {
                    mode = (*chordCountsIt).first.substr(tone.size()+1, tokenPos-tone.size()-1);
                    bass = (*chordCountsIt).first.substr(tokenPos+1, (*chordCountsIt).first.size()-tokenPos-1);
                }
            } else {
                size_t tokenPosEnd = (*chordCountsIt).first.find(")");
                mode = (*chordCountsIt).first.substr(tone.size()+1, tokenPos-tone.size()-1);
                addition = (*chordCountsIt).first.substr(tokenPos+1, tokenPosEnd-tokenPos-1);
                tokenPos = (*chordCountsIt).first.find("/");
                if (tokenPos != string::npos) {
                    bass = (*chordCountsIt).first.substr(tokenPos+1, (*chordCountsIt).first.size()-tokenPos-1);
                }
            }

            //cout << "chord:  " << (*chordCountsIt).first << " - ";
            chordNotes = build_chord_vector(mode, addition, bass);
            std::vector<string> fix_tones = {"C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"};
            /*cout << "notes: ";
            for (int k = 0; k < chordNotes.size(); k++)
                if ( chordNotes[k] == '1')
                    cout << fix_tones[k] << " ";*/
            //cout << endl;
            std::vector<string> tones = {"C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"};
            std::vector<string> tonesS = {"B#", "C#", "D", "D#", "Fb", "E#", "F#", "G", "G#", "A", "A#", "Cb"};
            while (tones[0] != tone && tonesS[0] != tone)  {
                rotate(chordNotes.begin(), chordNotes.end()-1, chordNotes.end());
                rotate(tones.begin(), tones.begin()+1, tones.end());
                rotate(tonesS.begin(), tonesS.begin()+1, tonesS.end());
            }

            chord_map_reduction[(*chordCountsIt).first] = chordNotes;
            //chord_map_reduction.insert(make_pair((*chordCountsIt).first, chordNotes));
        } else {
            //chord_map_reduction.insert(make_pair((*chordCountsIt).first, "00000000000"));
            chord_map_reduction[(*chordCountsIt).first] = "00000000000";
        }
    }
    count_and_show_reducted_chords();

}
string InputWords::build_chord_vector(const string& mode, const string& addition, const string& bass) {
    string chord = "000000000000";
    chord[0] = '1';
    if (mode.size() > 2) {    //ModeSize > 2
        if (mode.substr(0, 3) == "maj") {
            chord[4] = chord[7] = '1';
        } else if (mode.substr(0, 3) == "min") {
            chord[3] = chord[7] = '1';
        } else if (mode.substr(0, 3) == "dim") {
            chord[3] = chord[6] = '1';
        } else if (mode.substr(0, 3) == "aug") {
            chord[4] = chord[8] = '1';
        }
        if (mode.size() >= 4) {
            if (mode.substr(mode.size() - 4, 4) == "maj7") {
                chord[11] = '1';
            } else if (mode.substr(mode.size() - 4, mode.size()) == "min7") {
                chord[10] = '1';
            } else if (mode == "dim7" || mode.substr(mode.size() - 1, mode.size()) == "6") {
                chord[9] = '1';
            } else if (mode == "hdim7") {
                chord[3] = chord[6] = chord[10] = '1';
            } else if (mode == "maj9") {
                chord[11] = chord[2] = '1';
            } else if (mode == "min9") {
                chord[10] = chord[2] = '1';
            }
                //Talvez omitir notas no 11 e 13
            else if (mode == "maj11") {
                chord[11] = chord[2] = chord[5] = '1';
            } else if (mode == "min11") {
                chord[10] = chord[2] = chord[5] = '1';
            } else if (mode == "maj13") {
                chord[11] = chord[2] = chord[5] = chord[9] = '1';
            } else if (mode == "min13") {
                chord[10] = chord[2] = chord[5] = chord[9] = '1';
            } else if (mode == "sus4") {
                chord[5] = chord[7] = '1';
            } else if (mode == "sus2") {
                chord[2] = chord[7] = '1';
            }
        }

    } else {
        if (mode == "5") {
            chord[7] = '1';
        } else if (mode =="1") {}
        else {
            chord[4] = chord[7] = '1';
            if (mode == "7") {
                chord[10] = '1';
            } else if (mode == "9") {
                chord[10] = chord[2] = '1';
            } else if (mode == "11") {
                chord[10] = chord[2] = chord[5] = '1';
            } else if (mode == "13") {
                chord[10] = chord[2] = chord[5] = chord[9] = '1';
            }
        }
    }

    //cout << " addition " << addition;
    if (!addition.empty()) {
        size_t commaPos = addition.find(',');
        string note;
        size_t commaBefore = 0;
        do {
            if (commaPos == string::npos)
                note = addition.substr(commaBefore, addition.size()-commaBefore);
            else
                note = addition.substr(commaBefore, commaPos-commaBefore);
            chord = add_chord_note(chord, note);

            commaBefore = commaPos+1;
            commaPos = addition.find(',', commaPos+1);
        } while (commaPos != string::npos);
    }


    if(!bass.empty()) {
        chord = add_chord_note(chord, bass);
        //cout << ". bass " << bass;
    }
    return chord;
}

string InputWords::add_chord_note(string chord, string note) {
    vector<int> intervals = {0,2,4,5,7,9,11};
    map<int, int> interval_map;
    interval_map.insert(make_pair(7,11));
    interval_map.insert(make_pair(9,2));
    interval_map.insert(make_pair(5,7));
    interval_map.insert(make_pair(11,5));
    interval_map.insert(make_pair(13,9));
    interval_map.insert(make_pair(3,4));
    interval_map.insert(make_pair(1,0));
    int accident = 0;
    while (note[0] =='b') {
        accident -=1;
        note = note.substr(1,note.size()-1);
    }
    while (note[0] =='#') {
        accident +=1;
        note = note.substr(1,note.size()-1);
    }
    int degree = stoi(note);
    if (interval_map[degree]+accident >= 0)
        chord[interval_map[degree]+accident] = '1';
    else
        chord[11] = '1';
    return chord;
}

void InputWords::count_and_show_reducted_chords() {
    std::unordered_map<string, string>::iterator chordMRIt;
    for (chordMRIt = chord_map_reduction.begin(); chordMRIt != chord_map_reduction.end(); chordMRIt++) {
        if (reducted_chord_counts.find((*chordMRIt).second) == reducted_chord_counts.end())
            reducted_chord_counts[(*chordMRIt).second] = 1;
        else
            reducted_chord_counts[(*chordMRIt).second]++;
    }
    /*for (const auto& a: reducted_chord_counts) {
        cout <<a.first << " " << a.second << endl;
    }*/
}
void InputWords::change_words_to_reducted_chords() {
    for (auto  & w: input_words)
        for (auto & s: w)
            s.name = chord_map_reduction[s.name];
}
void InputWords::read_words_beatles(bool is_entire_music) {
    fs::path p = fs::current_path().parent_path();
    fs::path p2 = fs::current_path().parent_path();
    vector<vector<Symbol::Symbol>> input_words_entire;
    fs::path p1 = (p /= "resources/The_Beatles_Annotations/keylab");

    map<string, string> music_key;
    for(auto& pl: fs::recursive_directory_iterator(p1)) {
        if (!fs::is_directory(pl)) {
            //std::cout << pl.path() << '\n';
            string file_name = pl.path();
            //string extension = file_name.substr(file_name.size()-3, 3);
            if (file_name.substr(file_name.size()-3, 3).compare("lab") == 0) {
                std::ifstream ifs (pl.path(), std::ifstream::in);
                string s;
                getline(ifs,s);
                while (ifs.good()) {
                    string key = "";
                    if (s.find("Key") != string::npos) {
                        size_t key_start = s.find("Key");
                        key = s.substr(key_start+4, s.size()-key_start);
                        music_key[file_name.substr(file_name.find("/The Beatles/"))] = key;
                        ifs.close();
                        break;
                    }
                    getline(ifs,s);
                }
            }
        }
    }

    p2 /= "resources/The_Beatles_Annotations/chordlab";
    for(auto& pl: fs::recursive_directory_iterator(p2)) {
        if (!fs::is_directory(pl)) {
            std::cout << pl.path() << '\n';
            string file_name = pl.path();
            //string extension = file_name.substr(file_name.size()-3, 3);
            if (file_name.substr(file_name.size()-3, 3).compare("lab") == 0) {
                convert_file_to_word_beatles(pl.path(), 7, music_key[file_name.substr(file_name.find("/The Beatles/"))]);
                if (is_entire_music) {
                    vector<Symbol::Symbol> entire_word;
                    for (auto w: input_words)
                        entire_word.insert(entire_word.end(), w.begin(), w.end());
                    input_words_entire.push_back(entire_word);
                    input_words.clear();
                }
            }
        }
    }
    if (is_entire_music)
        input_words = input_words_entire;
    cout << "nSequences: " << input_words.size() << endl;
}
void InputWords::convert_file_to_word_beatles(const fs::path &path, unsigned long minSize, string tone) {
    string targeTone = "C";
    std::ifstream ifs (path, std::ifstream::in);
    string s;
    getline(ifs,s);
    vector<Symbol::Symbol> timedWord;
    vector<Symbol::Symbol> noTimedWord;
    vector<Symbol::Symbol> timedChordLine;
    vector<Symbol::Symbol> noTimedChordLine;
    int beat = 0 ;
    //string tone;
    //tone = "";
    while (ifs.good()) {
        size_t chord_start = s.find(' ', 0);
        chord_start = s.find(' ', chord_start+1);
        string current_symbol = s.substr(chord_start+1, s.size() - chord_start);
        current_symbol.erase(std::remove(current_symbol.begin(), current_symbol.end(), '*'), current_symbol.end());
        if (current_symbol.compare("N") != 0) {
            if (current_symbol.find(':', 0) == string::npos) {
                if (current_symbol.find('/', 0) == string::npos)
                    current_symbol += ":maj";
                else {
                    string aux = current_symbol.substr(0, current_symbol.find('/', 0));
                    string aux2 = current_symbol.substr(current_symbol.find('/', 0), current_symbol.size() - current_symbol.find('/', 0));
                    current_symbol = aux + ":maj" + aux2;
                }
            }
        }

        noTimedWord.emplace_back(current_symbol, 0, true, false);
        getline(ifs,s);
    }
    transpose_to(tone, targeTone, noTimedWord);
    input_words.push_back(noTimedWord);
    ifs.close();
}
void InputWords::read_words_brown() {
    fs::path p = fs::current_path().parent_path();
    cout << "Starting read Brown" << endl;
    fs::path p1 = (p /= "resources/brown/brownTokenizedPOS.csv");
    std::ifstream ifs (p1, std::ifstream::in);
    string s;
    getline(ifs,s);
    getline(ifs,s);
    int n = 1;
    while (ifs.good()) {
        vector<Symbol::Symbol> word;
        size_t bar = 0;

        while (bar != string::npos) {
            string symbol;
            size_t next_bar = s.find(' ', bar);
            if (next_bar != string::npos) {
                symbol = s.substr(bar, next_bar-bar);
                if (symbol[0] == '"')
                    symbol = symbol.substr(1, symbol.size()-1);
            }
            else {
                symbol = s.substr(bar, s.size());
                if (symbol[symbol.size()-1] == '"')
                    symbol[symbol.size()-1] =  '\0';
                word.emplace_back(Symbol::Symbol(symbol, 0, true, false));
                break;
            }
            word.emplace_back(Symbol::Symbol(symbol, 0, true, false));
            bar = next_bar+1;
        }
        //cout << word[0].name;
        input_words.emplace_back(word);
        getline(ifs,s);
    }
    cout << "Dataset size: " << input_words.size() << endl;
}
vector<Symbol::Symbol> InputWords::change_symbols_to_numbers(vector<Symbol::Symbol> v) {
    for (auto & s: v)
        s.name = to_string(s.id);
    for (auto & w: input_words)
        for (auto & s: w)
            s.name = v[s.id].name;

    return v;
}
void InputWords::read_words_conll2003() {
    fs::path p = fs::current_path().parent_path();
    cout << "Starting read Conll2003" << endl;
    fs::path p1 = (p /= "resources/conll2003/train_valid.txt");
    std::ifstream ifs (p1, std::ifstream::in);
    string s;
    getline(ifs,s);
    getline(ifs,s);
    getline(ifs,s);
    int n = 1;
    while (ifs.good()) {
        vector<Symbol::Symbol> word;
        size_t bar = 0;

        while (!s.empty()) {
            bar = 0;
            string symbol;
            bar = s.find(' ', bar);
            size_t next_bar = s.find(' ', bar+1);
            if (next_bar != string::npos) {
                symbol = s.substr(bar, next_bar-bar);

                symbol = symbol.substr(1, symbol.size()-1);
            }
            else {
                symbol = s.substr(bar, s.size());
                if (symbol[symbol.size()-1] == '"')
                    symbol[symbol.size()-1] =  '\0';
                word.emplace_back(Symbol::Symbol(symbol, 0, true, false));
                break;
            }
            word.emplace_back(Symbol::Symbol(symbol, 0, true, false));
            getline(ifs,s);
        }
        //cout << word[0].name;
        input_words.emplace_back(word);
        getline(ifs,s);
    }
    cout << "Dataset size: " << input_words.size() << endl;
}
void InputWords::read_words_brown_2() {
    fs::path p = fs::current_path().parent_path();
    cout << "Starting read Conll2003" << endl;
    fs::path p1 = (p /= "resources/brown/brown_files");

    for (auto di: fs::directory_iterator (p1)) {
        std::ifstream ifs (di.path(), std::ifstream::in);
        string s_path = di.path();
        if (s_path.compare("/home/henrique/CLionProjects/grammatical-inferences/resources/brown/brown_files/ca19") == 0)
            cout << "";

        string s;
        int n = 1;
        while (ifs.good()) {
            if (this->input_words.size() == 42555)
                cout << "";
            vector<Symbol::Symbol> word;
            size_t bar = 0;
            bool finish_word = false;
            while (!s.empty()) {
                bar = 0;
                string symbol;
                bar = s.find('/', bar);
                size_t next_bar = s.find(' ', bar+1);

                symbol = s.substr(bar, next_bar-bar);
                symbol = symbol.substr(1, symbol.size()-1);


                word.emplace_back(Symbol::Symbol(symbol, 0, true, false));





                if (next_bar == string::npos) {
                    if (symbol.compare(".") == 0 || symbol.compare("!") == 0 || symbol.compare(":") == 0 || symbol.compare(";") == 0) {
                        finish_word = true;
                        break;
                    }
                } else if (symbol.compare(".") == 0) {
                    input_words.emplace_back(word);
                    word.clear();
                }
                s = s.substr(next_bar + 1, s.size() - 1);


            }
            if (finish_word) {
                input_words.emplace_back(word);
                word.clear();
            }
            getline(ifs,s);
            if (s.compare("\t") == 0)
                s = "";
        }
        cout << "Dataset size: " << input_words.size() << endl;
    }
}
vector<Symbol::Symbol> InputWords::generate_terminals_and_limit_string(int max_length) {
    vector<Symbol::Symbol> terminals;
    vector<vector<Symbol::Symbol>> limit_words;
    for (auto &w : input_words ) {
        if (w.size() <= max_length) {
            limit_words.push_back(w);
            for (auto & s: w) {
                bool exist_s = false;
                for (auto s2: terminals) {
                    if (s2.name.compare(s.name) == 0) {
                        s = s2;
                        exist_s = true;
                        break;
                    }
                }
                if (!exist_s) {
                    s = Symbol::Symbol(s.name, terminals.size(), true, false);
                    terminals.push_back(s);
                }
            }
        }
    }
    input_words = limit_words;
    return terminals;
}
