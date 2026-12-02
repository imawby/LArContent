/**
 *  @file   larpandoracontent/LArThreeDReco/LArHitSplitting/CheatingSplitHitClusteringAlgorithm.h
 *
 *  @brief  Header file for the CheatingSplitHitClusteringAlgorithm class.
 *
 *  $Log: $
 */
#ifndef LAR_CHEATING_SPLIT_HIT_CLUSTERING_H
#define LAR_CHEATING_SPLIT_HIT_CLUSTERING_H 1

#include "Pandora/Algorithm.h"

namespace lar_content
{

/**
 *  @brief  CheatingSplitHitClusteringAlgorithm class
 */
class CheatingSplitHitClusteringAlgorithm : public pandora::Algorithm
{
public:
    /**
     *  @brief  Default constructor
     */
    CheatingSplitHitClusteringAlgorithm();

private:
    pandora::StatusCode Run();
    pandora::StatusCode ReadSettings(const pandora::TiXmlHandle xmlHandle);

    void GetMCToPfoMap(const pandora::CaloHitList *const pCaloHitList, const pandora::MCParticleList *const pMCParticleList, 
        const pandora::PfoList &pfoList, std::map<const pandora::MCParticle *, const pandora::ParticleFlowObject *> &mcToPfoMap);
    void ClusterHits(const std::map<const pandora::MCParticle *, const pandora::ParticleFlowObject *> &mcToPfoMap);
    void GetThreeDHit(const pandora::CaloHit *const pSplitCaloHit2D, const pandora::CaloHit *&pAssociatedCaloHit3D);
    std::string GetThreeDClusterListName(const pandora::CaloHit *const pCaloHit3D);
};

} // namespace lar_content

#endif // #ifndef LAR_CHEATING_SPLIT_HIT_CLUSTERING_H

