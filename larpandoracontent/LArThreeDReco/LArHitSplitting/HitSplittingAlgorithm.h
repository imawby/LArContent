/**
 *  @file   larpandoracontent/LArThreeDReco/LArHitSplitting/HitSplittingAlgorithm.h
 *
 *  @brief  Header file for the HitSplittingAlgorithm class.
 *
 *  $Log: $
 */
#ifndef LAR_HIT_SPLITTING_H
#define LAR_HIT_SPLITTING_H 1

#include "Pandora/Algorithm.h"

namespace lar_content
{

/**
 *  @brief  HitSplittingAlgorithm class
 */
class HitSplittingAlgorithm : public pandora::Algorithm
{
public:
    /**
     *  @brief  Default constructor
     */
    HitSplittingAlgorithm();

private:
    pandora::StatusCode Run();
    pandora::StatusCode ReadSettings(const pandora::TiXmlHandle xmlHandle);

    pandora::StatusCode CollectNuVertex(const pandora::HitType hitType, pandora::CartesianVector &nuVertex2D);
    pandora::StatusCode CollectVertexHits(const pandora::HitType hitType, const pandora::CartesianVector &nuVertex2D, pandora::CaloHitVector &vertexHits);

    void GetThreeDHits(pandora::CaloHitVector &caloHits3D);
    void GetThreeDHit(const pandora::CaloHit *const pCaloHit, const pandora::CaloHitVector &caloHits3D, const pandora::CaloHit *&pAssociatedCaloHit3D);
    void FillPfoToHitMap(const pandora::HitType hitType, std::map<const pandora::ParticleFlowObject *, pandora::CaloHitList> &pfoToHitMap);
    void RemoveHitsFromPfo(const pandora::CaloHit *const pCaloHit2D, const pandora::CaloHit *const pCaloHit3D, 
        std::map<const pandora::ParticleFlowObject *, pandora::CaloHitList> &pfoToHitMap);
    std::string GetThreeDClusterListName(const pandora::CaloHit *const pCaloHit3D);
    void CreateTwoDHit(const pandora::MCParticle *const pMC,const pandora::CaloHit *const pBaseCaloHit2D, const float hitCharge, const pandora::CaloHit *&pNewCaloHit2D);
    void CreateThreeDHit(const pandora::CaloHit *const pCaloHit2D, const pandora::CaloHit *const pBaseCaloHit3D, const pandora::CaloHit *&pNewCaloHit3D);

    std::string m_caloHitListNameU;
    std::string m_caloHitListNameV;
    std::string m_caloHitListNameW;
    std::string m_nuVertexListName;
    float m_vertexRegionRadius;
    float m_vertexRegionRadiusSq;
    float m_minWeightForSoleOwnership;
    float m_minWeightForNewHit;

    LArHitFactory m_larHitFactory; ///< Factory for creating LAr Hits during hit copying
};

} // namespace lar_content

#endif // #ifndef LAR_HIT_SPLITTING_H

