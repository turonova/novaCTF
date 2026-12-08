#pragma once

#include <string>
#include <vector>

/* STAR file reader as cryoCAT reads STAR files (cryocat/utils/starfileio.py, Starfile.read): data blocks with a loop of
 * columns, values separated by white space, comments from '#'. Blocks of "_name value" lines without a loop (as RELION 5
 * writes data_general) are read as one row, as cryoCAT's fix_relion5_star does before reading.
 */
class StarFile
{
public:

    struct Block
    {
        std::string specifier;
        std::vector<std::string> columns;       // without the leading '_'
        std::vector<std::vector<std::string>> rows;

        int column(const std::string& name) const;     // -1 if not present
        bool hasColumn(const std::string& name) const;

        // True if all values of the column are numbers (cryoCAT converts such columns to numbers)
        bool isNumeric(int column) const;
        double number(size_t row, int column) const;
    };

    StarFile(std::string fileName);

    int blockIndex(const std::string& specifier) const;    // -1 if not present

    std::vector<Block> blocks;
    std::string fileName;
};
