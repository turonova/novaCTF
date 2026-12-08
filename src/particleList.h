#pragma once

#include <string>
#include <vector>

class StarFile;

/* Particle list (motive list) read as cryoCAT reads it (cryocat/core/cryomotl.py) and converted to the motl fields
 * novaCTF needs: subtomogram id, tomogram id or name, position and shifts.
 * - em: EmMotl (EM file with 20 columns per particle)
 * - stopgap: StopgapMotl (data_stopgap_motivelist)
 * - relion: RelionMotl with its version detection (3.0, 3.1, 4.0; 5.1 single files read as 3.1), and RelionMotlv5 for
 *   files with RELION 5 or WarpTools columns
 * Positions are in the coordinate pixels of the file, 1 is the center of the first voxel (motl convention).
 */
class ParticleList
{
public:

    struct Particle
    {
        double subtomoId;
        double tomoId;
        std::string tomoName;       // STAR files: tomogram name of the particle ("" if the file has none)
        double x;
        double y;
        double z;
        double shiftX;
        double shiftY;
        double shiftZ;
        double pixelSize;           // coordinate pixel size from the file (Angstroms), 0 for EM and STOPGAP
    };

    ParticleList(std::string fileName, std::string format);

    /* Positions of RELION 5 files: centered coordinates (Angstroms) are placed relative to the given position of the
     * tilt series center (Angstroms from the origin of the coordinate frame; cryoCAT: tomogram size / 2) and the
     * shifts are applied as cryoCAT does (Motl.update_coordinates). No effect for other files.
     */
    void completePositions(const double tomogramCenter[3]);

    std::vector<Particle>& getParticles();
    bool isStarFile();      // RELION STAR file: the tomogram is selected by its name, otherwise by its number
    std::string getDescription();

private:

    void readEm(std::string fileName);
    void readStopgap(std::string fileName);
    void readRelion(std::string fileName);

    std::vector<double> relionPixelSizes(StarFile& star, int particlesBlock, int opticsBlock);
    void parseRelionSubtomoIds(StarFile& star, int particlesBlock, const std::string& subtomoIdName);
    void parseRelionTomoIds(StarFile& star, int particlesBlock, const std::string& tomoIdName, const std::string& subtomoIdName);

    std::vector<Particle> particles;
    bool starFile;                  // RELION STAR file
    double relionVersion;
    bool centeredCoordinates;       // RELION 5: rlnCenteredCoordinate*Angst
    std::string description;
};
