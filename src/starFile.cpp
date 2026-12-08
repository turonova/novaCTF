#include "starFile.h"
#include "exception.h"
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdlib.h>

using namespace std;

static vector<string> tokens(const string& line)
{
    string text = line.substr(0,line.find('#'));
    stringstream stream(text);

    vector<string> result;
    string token;
    while(stream >> token)
        result.push_back(token);

    return result;
}

static bool parseNumber(const string& value, double& number)
{
    const char* begin = value.c_str();
    char* end = nullptr;
    number = strtod(begin,&end);
    return end!=begin && *end=='\0';
}

StarFile::StarFile(string aFileName)
{
    fileName = aFileName;

    ifstream infile(fileName.c_str());
    if(!infile.good())
    {
        throw ExceptionFileOpen(fileName);
    }

    string line;
    bool inLoop = false;
    size_t lineNumber = 0;

    while(getline(infile,line))
    {
        lineNumber++;
        vector<string> lineTokens = tokens(line);

        if(lineTokens.empty())
            continue;

        const string& first = lineTokens[0];

        if(first.compare(0,5,"data_")==0)
        {
            Block block;
            block.specifier = first;
            blocks.push_back(block);
            inLoop = false;
        }
        else if(blocks.empty())
        {
            cout << "The STAR file " << fileName << " has values before the first data block (line " << lineNumber << ")!" << endl;
            exit(EXIT_FAILURE);
        }
        else if(first=="loop_")
        {
            inLoop = true;
        }
        else if(first[0]=='_')
        {
            Block& block = blocks.back();

            if(inLoop && block.rows.empty())
            {
                block.columns.push_back(first.substr(1));
            }
            else
            {
                // "_name value" outside of a loop: one row
                if(block.rows.empty())
                    block.rows.push_back(vector<string>());
                block.columns.push_back(first.substr(1));
                block.rows[0].push_back(lineTokens.size() > 1 ? lineTokens[1] : string());
            }
        }
        else
        {
            Block& block = blocks.back();

            if(!inLoop || lineTokens.size()!=block.columns.size())
            {
                cout << "The STAR file " << fileName << " has " << lineTokens.size() << " values on line " << lineNumber << ", " << block.columns.size() << " expected!" << endl;
                exit(EXIT_FAILURE);
            }

            block.rows.push_back(lineTokens);
        }
    }
}

int StarFile::blockIndex(const string& specifier) const
{
    for(size_t i=0; i<blocks.size(); i++)
        if(blocks[i].specifier==specifier)
            return (int)i;

    return -1;
}

int StarFile::Block::column(const string& name) const
{
    for(size_t i=0; i<columns.size(); i++)
        if(columns[i]==name)
            return (int)i;

    return -1;
}

bool StarFile::Block::hasColumn(const string& name) const
{
    return column(name) >= 0;
}

bool StarFile::Block::isNumeric(int columnIndex) const
{
    double number;
    for(size_t r=0; r<rows.size(); r++)
        if(!parseNumber(rows[r][columnIndex],number))
            return false;

    return true;
}

double StarFile::Block::number(size_t row, int columnIndex) const
{
    double value;
    if(!parseNumber(rows[row][columnIndex],value))
    {
        cout << "The value " << rows[row][columnIndex] << " of " << columns[columnIndex] << " is not a number!" << endl;
        exit(EXIT_FAILURE);
    }

    return value;
}
