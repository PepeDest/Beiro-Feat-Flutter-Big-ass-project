// opjdump: dump every object of an Origin project with liborigin (spreadsheets, workbooks, matrices,
// functions, graphs, notes, results log, project tree). Data go to tab-separated files in the output folder.
#include "OriginFile.h"
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
using namespace std;

static string clean(string s) { for (auto &c : s) if (c=='\t'||c=='\n'||c=='\r') c=' '; return s; }
static string fname(const string &s) { string o; for (char c : s) o += (isalnum((unsigned char)c)||c=='-'||c=='_') ? c : '_'; return o; }

static void writeSheet(const Origin::SpreadSheet &sp, const string &path) {
    ofstream f(path);
    for (size_t j=0;j<sp.columns.size();j++) f << (j?"\t":"") << clean(sp.columns[j].name);
    f << "\n";
    for (size_t j=0;j<sp.columns.size();j++) f << (j?"\t":"") << clean(sp.columns[j].comment);
    f << "\n";
    size_t n=0; for (auto &c: sp.columns) n = max(n, c.data.size());
    f.precision(15);
    for (size_t i=0;i<n;i++) {
        for (size_t j=0;j<sp.columns.size();j++) {
            if (j) f << "\t";
            const auto &c = sp.columns[j];
            if (i < c.data.size()) {
                Origin::variant v(c.data[i]);
                if (v.type()==Origin::variant::V_DOUBLE) { double d=v.as_double(); if (d!=_ONAN) f << d; }
                else if (v.type()==Origin::variant::V_STRING) f << clean(v.as_string());
            }
        }
        f << "\n";
    }
}
static void sheetInfo(const Origin::SpreadSheet &sp, const string &indent) {
    for (auto &c : sp.columns)
        cout << indent << "col " << c.name << " type=" << c.type << " rows=" << c.data.size()
             << (c.comment.empty()?"":" comment=\""+clean(c.comment)+"\"")
             << (c.command.empty()?"":" formula=\""+clean(c.command)+"\"") << "\n";
}

int main(int argc, char *argv[]) {
    if (argc < 3) { cout << "usage: opjdump file.opj outdir\n"; return 1; }
    string out = argv[2];
    OriginFile opj(argv[1]);
    if (!opj.parse()) { cout << "parse failed\n"; return 1; }
    cout << "version " << opj.version() << "\n";
    cout << "spreads " << opj.spreadCount() << " excels " << opj.excelCount() << " matrices " << opj.matrixCount()
         << " functions " << opj.functionCount() << " graphs " << opj.graphCount() << " notes " << opj.noteCount()
         << " datasets " << opj.datasetCount() << "\n";
    cout << "\n== PROJECT TREE\n";
    const tree<Origin::ProjectNode> *t = opj.project();
    for (auto it = t->begin(); it != t->end(); ++it)
        cout << string(2*t->depth(it), ' ') << it->name << " [type " << it->type << "]\n";
    cout << "\n== SPREADSHEETS\n";
    for (size_t s=0;s<opj.spreadCount();s++) {
        auto &sp = opj.spread(s);
        cout << "spread " << sp.name << " label=\"" << clean(sp.label) << "\" cols=" << sp.columns.size() << " maxRows=" << sp.maxRows << "\n";
        sheetInfo(sp, "   ");
        writeSheet(sp, out + "/spread_" + fname(sp.name) + ".tsv");
    }
    cout << "\n== WORKBOOKS\n";
    for (size_t e=0;e<opj.excelCount();e++) {
        auto &ex = opj.excel(e);
        cout << "excel " << ex.name << " label=\"" << clean(ex.label) << "\" sheets=" << ex.sheets.size() << "\n";
        for (size_t k=0;k<ex.sheets.size();k++) {
            auto &sp = ex.sheets[k];
            cout << "  sheet " << k << " " << sp.name << " cols=" << sp.columns.size() << "\n";
            sheetInfo(sp, "     ");
            writeSheet(sp, out + "/excel_" + fname(ex.name) + "_" + to_string(k) + "_" + fname(sp.name) + ".tsv");
        }
    }
    cout << "\n== MATRICES\n";
    for (size_t m=0;m<opj.matrixCount();m++) {
        auto &mx = opj.matrix(m);
        cout << "matrix " << mx.name << " label=\"" << clean(mx.label) << "\" sheets=" << mx.sheets.size() << "\n";
        for (size_t k=0;k<mx.sheets.size();k++) {
            auto &ms = mx.sheets[k];
            cout << "  sheet " << ms.name << " " << ms.rowCount << "x" << ms.columnCount << "\n";
            ofstream f(out + "/matrix_" + fname(mx.name) + "_" + to_string(k) + ".tsv"); f.precision(15);
            for (int r=0;r<ms.rowCount;r++) { for (int c=0;c<ms.columnCount;c++) { size_t i=r*ms.columnCount+c; f << (c?"\t":"") << (i<ms.data.size()?ms.data[i]:0); } f << "\n"; }
        }
    }
    cout << "\n== FUNCTIONS\n";
    for (size_t i=0;i<opj.functionCount();i++) cout << opj.function(i).name << " = " << opj.function(i).formula << "\n";
    cout << "\n== GRAPHS\n";
    for (size_t g=0;g<opj.graphCount();g++) {
        auto &gr = opj.graph(g);
        cout << "graph " << gr.name << " label=\"" << clean(gr.label) << "\" layers=" << gr.layers.size() << (gr.isLayout?" layout":"") << "\n";
        for (size_t l=0;l<gr.layers.size();l++) {
            auto &ly = gr.layers[l];
            cout << "  layer " << l << " x=[" << ly.xAxis.min << "," << ly.xAxis.max << "] y=[" << ly.yAxis.min << "," << ly.yAxis.max << "]"
                 << " xlabel=\"" << clean(ly.xAxis.formatAxis[0].label.text) << "\" ylabel=\"" << clean(ly.yAxis.formatAxis[0].label.text) << "\"\n";
            if (!ly.legend.text.empty()) cout << "    legend: " << clean(ly.legend.text) << "\n";
            for (auto &tx : ly.texts) cout << "    text: " << clean(tx.text) << "\n";
            for (auto &cv : ly.curves) cout << "    curve data=" << cv.dataName << " x=" << cv.xDataName << ":" << cv.xColumnName << " y=" << cv.yColumnName << " type=" << (int)cv.type << "\n";
        }
    }
    cout << "\n== NOTES\n";
    for (size_t n=0;n<opj.noteCount();n++) {
        auto &nt = opj.note(n);
        cout << "note " << nt.name << " label=\"" << clean(nt.label) << "\" chars=" << nt.text.size() << "\n";
        ofstream f(out + "/note_" + fname(nt.name) + ".txt"); f << nt.text;
    }
    cout << "\n== RESULTS LOG\n" << opj.resultsLogString() << "\n";
    return 0;
}
