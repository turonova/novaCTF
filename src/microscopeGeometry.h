# pragma once

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <iostream>
#include <vector>
#include "common.h"
#include "mrcStack.h"
#include "parameterSetup.h"
#include "projectionModel.h"
#include "pipelineKernels.h"
//#include "volume.h"
#include "geometrySetup.h"
#include "tiltSeries.h"
#include <set>


/**	Class to store geometry of the stage
*	Handles rotations according to given angle
**/
class Geometry
{

public:

	/*Projection set data dependent*/

	novaCTF::Vec3f mDetector;			//coordinates of left upper corner of the detector (without rotation)
	novaCTF::Vec3f mSource;				//coordinates of left upper corner of the source (without rotation)
	novaCTF::Vec3f mHorizontalPitch;		//pitch in horizontal direction (without rotation)
	novaCTF::Vec3f mVerticalPitch;		//pitch in vertical direction (without rotation)

	std::vector<float> mTiltAngles;			//list of the angles for the projection set
	float mXAxisTiltAngle;		//tilt of the beam

	/* Volume data dependent*/
	novaCTF::Vec3f	mPosition;					//position of the volume - front bottom left corner
    novaCTF::Vec3f	mVoxelSize;					//voxel size

	/* General */
	GeometrySetup mSetup;		//geometry setup

	//Geometry(MRCStack& aProjData,Volume& aVolume, string aTiltAnglesFileName, float aXAxisTiltAngle, Vec2f zShift);
	Geometry(MRCStack& aStack, ParameterSetup& aParams, TiltSeries& aTiltSeries);

	~Geometry();

	void setProjectionGeometry(unsigned int aProjectionIndex);

	float computeRayTraversalLength();
	novaCTF::Vec4f voxelProjectionBoundaries();
	float getAngleInDegrees(unsigned int aProjectionIndex);
	float getAngleInRadians(unsigned int aProjectionIndex);
	void generateFocusGrid(std::vector<unsigned int>& sliceDefocusSplit, unsigned int numberOfParts,VolumeThickness thicknessType);
	float computeVolumeThickness(VolumeThickness volumeThickness);
	void calculateGridCenters(std::vector<std::vector<std::vector<float>>>& newDefocusCenters, std::vector<std::vector<float>>& defocusCenters, unsigned int numberOfParts, VolumeThickness volumeThickness, float pixelSize,float zShift);
	novaCTF::Vec3f getVolumeBBoxMin();
	novaCTF::Vec3f getVolumeBBoxMax();
	unsigned int computeNumberOfParts(float stripeSize, float pixelSize, VolumeThickness volumeThickness);

	novaCTF::TiltModel tiltModel(unsigned int aProjectionIndex);
	novaCTF::PlaneGrid planeGrid(unsigned int numberOfParts, VolumeThickness volumeThickness);

private:

		void rotate(novaCTF::Vec3f &aCoord, float aTiltAngle);
		void setVolumeGeometry(novaCTF::Vec3ui volumeResolution);
		void loadTiltAngles(string aTiltAnglesFileName);
		void loadAlignment(string aAlignmentFileName);
		unsigned int getDefocusID(std::vector<novaCTF::Vec4f>& focusGrid, Vec2f point);
		novaCTF::Vec2f projectPointOnDetector(Vec3f point);

		float pretilt;

		/* Projection model */
		float mXAxisTiltInDegrees;
		float mAxisOffset;					//offset of the tilt axis from the center of the aligned images
		novaCTF::Vec2f mZShift;				//SHIFT in x and z
		novaCTF::Vec3ui mVolumeResolution;
		novaCTF::Vec2ui mAlignedImageResolution;
		float mBinning;						//unbinned pixels per reconstruction pixel
		float mRawScale;					//raw image pixels per unbinned pixel
		novaCTF::Vec2f mRawImageCenter;			//center of the raw images in raw pixels
		novaCTF::Vec3f mVolumeCenter;			//voxel that projects to the center of the aligned image
		float mBeamDirection;
		std::set<unsigned int> mExcludedProjections;
		std::vector<std::vector<float>> mAlignment;	//IMOD .xf transform for each projection: a11 a12 a21 a22 dx dy
		std::vector<std::vector<float>> mZFactors;	//ZFACTORFILE factors for each projection (as in the file)

};
