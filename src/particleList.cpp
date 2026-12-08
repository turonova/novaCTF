#include "particleList.h"
#include "starFile.h"
#include "exception.h"
#include <fstream>
#include <iostream>
#include <regex>
#include <set>
#include <sstream>
#include <string.h>
#include <stdint.h>
#include <math.h>

using namespace std;

static void particleError(const string& message)
{
    cout << message << endl;
    exit(EXIT_FAILURE);
}

ParticleList::ParticleList(string fileName, string format)
{
    starFile = false;
    relionVersion = 0.0;
    centeredCoordinates = false;

    if(format=="em")
        readEm(fileName);
    else if(format=="stopgap")
        readStopgap(fileName);
    else if(format=="relion")
        readRelion(fileName);
    else
        particleError("ParticleFileFormat has to be em, stopgap or relion!");

    if(particles.empty())
        particleError("The particle file " + fileName + " contains no particles!");
}

std::vector<ParticleList::Particle>& ParticleList::getParticles()
{
    return particles;
}

bool ParticleList::isStarFile()
{
    return starFile;
}

string ParticleList::getDescription()
{
    return description;
}

/* EmMotl.read_in: EM file (512 byte header, data type code in byte 3, dimensions from byte 4, data in the byte order of
 * the machine as the emfile package reads it); the first section holds one particle per row with the 20 motl columns
 * score, geom1, geom2, subtomo_id, tomo_id, object_id, subtomo_mean, x, y, z, shift_x, shift_y, shift_z, ...
 */
void ParticleList::readEm(string fileName)
{
    ifstream infile(fileName.c_str(), ios::binary);
    if(!infile.good())
    {
        throw ExceptionFileOpen(fileName);
    }

    char header[512];
    infile.read(header,512);
    if(infile.gcount()!=512)
        particleError(fileName + " is not an EM motl file: it is shorter than the 512-byte EM header.");

    int dataType = (int)(signed char)header[3];
    int32_t dimensions[3];
    memcpy(dimensions,header + 4,sizeof(dimensions));

    size_t itemSize = 0;
    switch(dataType)
    {
        case 1: itemSize = 1; break;
        case 2: itemSize = 2; break;
        case 4: itemSize = 4; break;
        case 5: itemSize = 4; break;
        case 9: itemSize = 8; break;
        default: particleError(fileName + " is not an EM motl file: its header names no supported EM data type.");
    }

    if(dimensions[0]!=20)
    {
        stringstream message;
        message << "Provided file contains " << dimensions[0] << " columns, while 20 columns are expected.";
        particleError(message.str());
    }

    if(dimensions[1] <= 0 || dimensions[2] <= 0)
        particleError(fileName + " is not an EM motl file: its header names no size.");

    infile.seekg(0,ios::end);
    size_t fileSize = (size_t)infile.tellg();
    size_t numberOfValues = (size_t)dimensions[0]*dimensions[1]*dimensions[2];
    if(512 + numberOfValues*itemSize > fileSize)
        particleError(fileName + " is not an EM motl file: it is shorter than its EM header says.");

    // The first section only, as cryoCAT takes it
    size_t rows = (size_t)dimensions[1];
    vector<char> data(20*rows*itemSize);
    infile.seekg(512);
    infile.read(data.data(),data.size());

    for(size_t r=0; r<rows; r++)
    {
        double values[20];
        for(int c=0; c<20; c++)
        {
            const char* item = &data[(r*20 + c)*itemSize];
            switch(dataType)
            {
                case 1: { int8_t v; memcpy(&v,item,1); values[c] = v; break; }
                case 2: { int16_t v; memcpy(&v,item,2); values[c] = v; break; }
                case 4: { int32_t v; memcpy(&v,item,4); values[c] = v; break; }
                case 5: { float v; memcpy(&v,item,4); values[c] = v; break; }
                default: { double v; memcpy(&v,item,8); values[c] = v; break; }
            }
        }

        Particle particle;
        particle.subtomoId = values[3];
        particle.tomoId = values[4];
        particle.x = values[7];
        particle.y = values[8];
        particle.z = values[9];
        particle.shiftX = values[10];
        particle.shiftY = values[11];
        particle.shiftZ = values[12];
        particle.pixelSize = 0.0;
        particles.push_back(particle);
    }

    description = "EM motl";
}

// StopgapMotl.read_in and convert_to_motl (without keep_halfsets): the columns of data_stopgap_motivelist
void ParticleList::readStopgap(string fileName)
{
    StarFile star(fileName);
    starFile = true;

    int blockIndex = star.blockIndex("data_stopgap_motivelist");
    if(blockIndex < 0)
        particleError(fileName + " is not a STOPGAP motl file: it has no data_stopgap_motivelist block.");

    const StarFile::Block& block = star.blocks[blockIndex];
    const char* names[8] = {"subtomo_num", "tomo_num", "orig_x", "orig_y", "orig_z", "x_shift", "y_shift", "z_shift"};
    int columns[8];

    for(int i=0; i<8; i++)
    {
        columns[i] = block.column(names[i]);
        if(columns[i] < 0)
            particleError(string("The STOPGAP motl file ") + fileName + " has no column " + names[i] + "!");
    }

    for(size_t r=0; r<block.rows.size(); r++)
    {
        Particle particle;
        particle.subtomoId = block.number(r,columns[0]);
        particle.tomoId = block.number(r,columns[1]);
        particle.x = block.number(r,columns[2]);
        particle.y = block.number(r,columns[3]);
        particle.z = block.number(r,columns[4]);
        particle.shiftX = block.number(r,columns[5]);
        particle.shiftY = block.number(r,columns[6]);
        particle.shiftZ = block.number(r,columns[7]);
        particle.pixelSize = 0.0;
        particles.push_back(particle);
    }

    // The tomogram is selected by its number
    starFile = false;
    description = "STOPGAP motl";
}

/* RelionMotl.read_in, set_version, set_pixel_size, convert_shifts, parse_tomo_id and parse_subtomo_id (without custom
 * name formats), and RelionMotlv5.convert_to_motl. cryoCAT leaves the choice of RELION 5 (RelionMotlv5) to the user;
 * here a file with rlnCenteredCoordinateXAngst (RELION 5) or with all WarpTools columns (RelionMotlv5.check_isWarp) is
 * read as RelionMotlv5 with version 5.0, all others with RelionMotl and its version detection. A single RELION 5.1 file
 * (RelionMotlv5_1 without tomograms) has the columns of 3.1 and is read exactly as 3.1.
 */
void ParticleList::readRelion(string fileName)
{
    StarFile star(fileName);
    starFile = true;

    vector<string> specifiers;
    for(size_t i=0; i<star.blocks.size(); i++)
        specifiers.push_back(star.blocks[i].specifier);

    // _get_data_particles_id and _get_optics_id
    int particlesBlock = star.blockIndex("data_particles");
    if(particlesBlock < 0)
        particlesBlock = star.blockIndex("data_");
    if(particlesBlock < 0)
    {
        for(size_t i=0; i<specifiers.size() && particlesBlock < 0; i++)
            if(specifiers[i].find("data_")!=string::npos && specifiers[i]!="data_optics")
                particlesBlock = (int)i;
    }
    if(particlesBlock < 0)
        particleError("The starfile does not contain particle list.");

    int opticsBlock = star.blockIndex("data_optics");
    const StarFile::Block& p = star.blocks[particlesBlock];

    bool hasRlnColumn = false;
    for(size_t i=0; i<p.columns.size(); i++)
        hasRlnColumn = hasRlnColumn || p.columns[i].compare(0,3,"rln")==0;
    if(!hasRlnColumn)
        particleError(fileName + " is not a RELION star file: it has no RELION (_rln) columns.");

    // get_version_from_file, then set_version from the columns
    double version = 0.0;
    for(size_t i=0; i<specifiers.size(); i++)
    {
        if(specifiers[i]=="data_")
            version = 3.0;
        else if(specifiers[i]=="data_particles")
            version = (star.blocks[i].hasColumn("rlnTomoName") || star.blocks[i].hasColumn("rlnTomoParticleName")) ? 4.0 : 3.1;
    }

    if(version==0.0)
    {
        if(p.hasColumn("rlnTomoName") || p.hasColumn("rlnTomoParticleName"))
            version = 4.0;
        else if(p.hasColumn("rlnMicrographName") && p.hasColumn("rlnOriginXAngst"))
            version = 3.1;
        else if(p.hasColumn("rlnMicrographName") && p.hasColumn("rlnOriginX"))
            version = 3.0;
        else
        {
            version = 3.1;
            cout << "WARNING: Could not determine the version from the data. The version is set to 3.1." << endl;
        }
    }

    // RelionMotlv5: RELION 5 centered coordinates, or WarpTools (check_isWarp)
    const char* warpColumns[15] = {"rlnTomoName", "rlnTomoParticleId", "rlnCoordinateX", "rlnCoordinateY", "rlnCoordinateZ", "rlnAngleRot", "rlnAngleTilt", "rlnAnglePsi",
                                   "rlnTomoParticleName", "rlnOpticsGroup", "rlnImageName", "rlnOriginXAngst", "rlnOriginYAngst", "rlnOriginZAngst", "rlnTomoVisibleFrames"};
    bool isWarp = true;
    for(int i=0; i<15; i++)
        isWarp = isWarp && p.hasColumn(warpColumns[i]);

    centeredCoordinates = p.hasColumn("rlnCenteredCoordinateXAngst");
    bool relion5 = centeredCoordinates || isWarp;
    if(relion5)
        version = 5.0;

    relionVersion = version;

    // get_version_specific_names
    string tomoIdName, subtomoIdName;
    vector<string> shiftNames;
    if(version <= 3.0)
    {
        tomoIdName = "rlnMicrographName";
        subtomoIdName = "rlnImageName";
        shiftNames = {"rlnOriginX", "rlnOriginY", "rlnOriginZ"};
    }
    else if(version==3.1 || version==5.1)
    {
        tomoIdName = "rlnMicrographName";
        subtomoIdName = "rlnImageName";
        shiftNames = {"rlnOriginXAngst", "rlnOriginYAngst", "rlnOriginZAngst"};
    }
    else
    {
        tomoIdName = "rlnTomoName";
        subtomoIdName = "rlnTomoParticleName";
        shiftNames = {"rlnOriginXAngst", "rlnOriginYAngst", "rlnOriginZAngst"};
    }

    vector<double> pixelSizes = relionPixelSizes(star,particlesBlock,opticsBlock);

    size_t n = p.rows.size();
    particles.resize(n);

    const char* coordinateNames[3] = {"rlnCoordinateX", "rlnCoordinateY", "rlnCoordinateZ"};
    const char* centeredNames[3] = {"rlnCenteredCoordinateXAngst", "rlnCenteredCoordinateYAngst", "rlnCenteredCoordinateZAngst"};

    for(size_t r=0; r<n; r++)
    {
        Particle& particle = particles[r];
        particle.pixelSize = pixelSizes[r];

        double position[3];
        double shift[3];
        for(int a=0; a<3; a++)
        {
            // Missing columns are 0 (cryoCAT fills the missing values with 0)
            int c = p.column(centeredCoordinates ? centeredNames[a] : coordinateNames[a]);
            position[a] = (c >= 0) ? p.number(r,c) : 0.0;

            // convert_shifts: the motl shifts are the negative RELION origins, in pixels from version 3.1
            int s = p.column(shiftNames[a]);
            shift[a] = (s >= 0) ? -p.number(r,s) : 0.0;
            if(version >= 3.1)
                shift[a] /= particle.pixelSize;
        }

        particle.x = position[0];
        particle.y = position[1];
        particle.z = position[2];
        particle.shiftX = shift[0];
        particle.shiftY = shift[1];
        particle.shiftZ = shift[2];
    }

    parseRelionTomoIds(star,particlesBlock,tomoIdName,subtomoIdName);
    parseRelionSubtomoIds(star,particlesBlock,subtomoIdName);

    // RELION 4 and WarpTools coordinates are often in unbinned tilt series pixels
    if(opticsBlock >= 0 && (version==4.0 || isWarp))
    {
        const StarFile::Block& o = star.blocks[opticsBlock];
        int c = o.column("rlnTomoTiltSeriesPixelSize");
        if(c >= 0 && o.isNumeric(c) && fabs(o.number(0,c) - particles[0].pixelSize) > 1.0e-3)
            cout << "WARNING: the coordinates are converted with the pixel size " << particles[0].pixelSize << " A (as cryoCAT reads it), the optics give rlnTomoTiltSeriesPixelSize "
                 << o.number(0,c) << " A!" << endl;
    }

    stringstream text;
    text << "RELION " << version << (centeredCoordinates ? " (centered coordinates)" : (isWarp ? " (WarpTools)" : "")) << " STAR file";
    description = text.str();
}

/* RelionMotl.set_pixel_size: rlnPixelSize of the particles, else rlnImagePixelSize of the optics (one group, or the
 * group of each particle); without a pixel size the file is an error (cryoCAT uses 1.0 with a warning)
 */
vector<double> ParticleList::relionPixelSizes(StarFile& star, int particlesBlock, int opticsBlock)
{
    const StarFile::Block& p = star.blocks[particlesBlock];
    vector<double> sizes(p.rows.size(),1.0);

    int c = p.column("rlnPixelSize");
    if(c >= 0)
    {
        for(size_t r=0; r<p.rows.size(); r++)
            sizes[r] = p.number(r,c);
        return sizes;
    }

    if(opticsBlock < 0)
        particleError("Could not determine the pixel size from the data of " + star.fileName + " (no rlnPixelSize and no data_optics)!");

    const StarFile::Block& o = star.blocks[opticsBlock];
    int opticsSize = o.column("rlnImagePixelSize");
    int opticsGroup = o.column("rlnOpticsGroup");

    if(opticsSize < 0 || opticsGroup < 0)
        particleError("Could not find 'rlnImagePixelSize' or 'rlnOpticsGroup' in the optics of " + star.fileName + " to determine the pixel size!");

    if(o.rows.size()==1)
    {
        sizes.assign(p.rows.size(),o.number(0,opticsSize));
        return sizes;
    }

    int particleGroup = p.column("rlnOpticsGroup");
    if(particleGroup < 0)
        particleError("The particles have no rlnOpticsGroup to assign the pixel sizes of the optics groups.");

    for(size_t r=0; r<p.rows.size(); r++)
    {
        bool found = false;
        for(size_t g=0; g<o.rows.size() && !found; g++)
        {
            if(o.rows[g][opticsGroup]==p.rows[r][particleGroup] || (o.isNumeric(opticsGroup) && p.isNumeric(particleGroup) && o.number(g,opticsGroup)==p.number(r,particleGroup)))
            {
                sizes[r] = o.number(g,opticsSize);
                found = true;
            }
        }

        if(!found)
            particleError("Pixel size could not be assigned for some particles. Check optics groups.");
    }

    return sizes;
}

static const regex& nameEnding()
{
    static const regex pattern("(_[0-9\\.]+A(?:px)?)?\\.[a-zA-Z0-9]+$", regex::icase);
    return pattern;
}

static vector<string> numbersIn(const string& text)
{
    static const regex digits("\\d+");
    vector<string> numbers;
    for(sregex_iterator it(text.begin(),text.end(),digits); it!=sregex_iterator(); ++it)
        numbers.push_back(it->str());
    return numbers;
}

// rsplit("/", 1)[-1] and rsplit("/", 1)[0] of Python
static string lastPart(const string& path)
{
    size_t slash = path.rfind('/');
    return slash==string::npos ? path : path.substr(slash + 1);
}

static string firstPart(const string& path)
{
    size_t slash = path.rfind('/');
    return slash==string::npos ? path : path.substr(0,slash);
}

// RelionMotl.parse_tomo_id; the tomogram name is the value of the tomogram column
void ParticleList::parseRelionTomoIds(StarFile& star, int particlesBlock, const string& tomoIdName, const string& subtomoIdName)
{
    const StarFile::Block& p = star.blocks[particlesBlock];
    int tomoColumn = p.column(tomoIdName);
    int subtomoColumn = p.column(subtomoIdName);

    for(size_t r=0; r<p.rows.size(); r++)
        particles[r].tomoName = (tomoColumn >= 0) ? p.rows[r][tomoColumn] : string();

    if(tomoColumn >= 0)
    {
        bool numeric = p.isNumeric(tomoColumn);
        for(size_t r=0; r<p.rows.size(); r++)
        {
            if(numeric)
                particles[r].tomoId = p.number(r,tomoColumn);
            else
            {
                string clean = regex_replace(lastPart(p.rows[r][tomoColumn]),nameEnding(),"");
                vector<string> numbers = numbersIn(clean);
                if(numbers.empty())
                    particleError("No tomogram number in " + p.rows[r][tomoColumn] + "!");
                particles[r].tomoId = stod(numbers.back());
            }
        }
    }
    else if(subtomoColumn >= 0)
    {
        bool lastEntry = relionVersion <= 3.1 || relionVersion==5.1;
        bool numeric = p.isNumeric(subtomoColumn);
        for(size_t r=0; r<p.rows.size(); r++)
        {
            if(numeric)
                particles[r].tomoId = p.number(r,subtomoColumn);
            else
            {
                const string& name = p.rows[r][subtomoColumn];
                string clean = regex_replace(lastEntry ? lastPart(name) : firstPart(name),nameEnding(),"");
                vector<string> numbers = numbersIn(clean);
                if(numbers.empty())
                    particleError("No tomogram number in " + name + "!");
                particles[r].tomoId = stod(numbers.size() >= 2 ? numbers[numbers.size() - 2] : numbers.back());
            }
        }
    }
    else
    {
        cout << "WARNING: Neither '" << tomoIdName << "' nor '" << subtomoIdName << "' is present in the star file; setting tomo_id to 1 for all particles." << endl;
        for(size_t r=0; r<p.rows.size(); r++)
            particles[r].tomoId = 1.0;
    }
}

/* RelionMotl.parse_subtomo_id: the numbers of the subtomogram names, renumbered from 1 if they are not unique, and
 * renumbered by the half sets if rlnRandomSubset has two values
 */
void ParticleList::parseRelionSubtomoIds(StarFile& star, int particlesBlock, const string& subtomoIdName)
{
    const StarFile::Block& p = star.blocks[particlesBlock];
    size_t n = p.rows.size();
    vector<double> ids(n);

    int c = p.column(subtomoIdName);
    if(c >= 0)
    {
        bool numeric = p.isNumeric(c);
        static const regex onlyDigits("^\\d+$");

        for(size_t r=0; r<n; r++)
        {
            if(numeric)
            {
                ids[r] = p.number(r,c);
                continue;
            }

            string name = lastPart(p.rows[r][c]);
            if(relionVersion!=5.1 && relionVersion >= 4.0 && regex_match(name,onlyDigits))
                ids[r] = stod(name);
            else
            {
                vector<string> numbers = numbersIn(regex_replace(name,nameEnding(),""));
                if(numbers.empty())
                    particleError("No subtomogram number in " + p.rows[r][c] + "!");
                ids[r] = stod(numbers.back());
            }
        }
    }
    else
    {
        cout << "WARNING: '" << subtomoIdName << "' is not present in the star file; numbering subtomo_id from 1 to N." << endl;
        for(size_t r=0; r<n; r++)
            ids[r] = (double)(r + 1);
    }

    if(set<double>(ids.begin(),ids.end()).size()!=n)
    {
        for(size_t r=0; r<n; r++)
            ids[r] = (double)(r + 1);
    }

    int subset = p.column("rlnRandomSubset");
    if(subset >= 0 && p.isNumeric(subset) && n > 0)
    {
        set<double> values;
        for(size_t r=0; r<n; r++)
            values.insert(p.number(r,subset));

        if(values.size()==2)
        {
            vector<double> halfset(n);
            for(size_t r=0; r<n; r++)
            {
                double m = fmod(p.number(r,subset),2.0);
                halfset[r] = (m < 0.0) ? m + 2.0 : m;
            }

            long long current = (halfset[0]==1.0) ? 1 : 2;
            ids[0] = (double)current;
            for(size_t r=1; r<n; r++)
            {
                if((current%2==1 && halfset[r]==1.0) || (current%2==0 && halfset[r]==0.0))
                    current += 2;
                else
                    current += 1;
                ids[r] = (double)current;
            }
        }
    }

    for(size_t r=0; r<n; r++)
        particles[r].subtomoId = ids[r];
}

void ParticleList::completePositions(const double tomogramCenter[3])
{
    if(relionVersion!=5.0)
        return;

    for(size_t i=0; i<particles.size(); i++)
    {
        Particle& particle = particles[i];
        double* position[3] = {&particle.x, &particle.y, &particle.z};
        double* shift[3] = {&particle.shiftX, &particle.shiftY, &particle.shiftZ};

        for(int a=0; a<3; a++)
        {
            // convert_coordinates_merge: tomogram size / 2 (here the center) + centered coordinate / pixel size
            if(centeredCoordinates)
                *position[a] = tomogramCenter[a]/particle.pixelSize + *position[a]/particle.pixelSize;

            // update_coordinates: the shifts are applied and the positions rounded half away from zero
            double shifted = *position[a] + *shift[a];
            double rounded = (shifted >= 0.0) ? floor(shifted + 0.5) : -floor(-shifted + 0.5);
            *position[a] = rounded;
            *shift[a] = shifted - rounded;
        }
    }
}
