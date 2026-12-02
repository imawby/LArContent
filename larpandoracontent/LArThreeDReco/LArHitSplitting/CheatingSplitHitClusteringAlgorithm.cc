/**
 *  @file   larpandoracontent/LArThreeDReco/LArHitSplitting/CheatingSplitHitClusteringAlgorithm.cc
 *
 *  @brief  Implementation of the CheatingSplitHitClusteringAlgorithm class.
 *
 *  $Log: $
 */

#include "Pandora/AlgorithmHeaders.h"

#include "larpandoracontent/LArHelpers/LArHierarchyHelper.h"
#include "larpandoracontent/LArHelpers/LArMCParticleHelper.h"

#include "larpandoracontent/LArThreeDReco/LArHitSplitting/CheatingSplitHitClusteringAlgorithm.h"

using namespace pandora;

namespace lar_content
{

CheatingSplitHitClusteringAlgorithm::CheatingSplitHitClusteringAlgorithm()
{
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode CheatingSplitHitClusteringAlgorithm::Run()
{
    // Get Lists
    const CaloHitList *pCaloHitList(nullptr);
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, "CaloHitList2D", pCaloHitList));
    const MCParticleList *pMCParticleList(nullptr);
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, "Input", pMCParticleList));
    PfoList pfoList;
    for (const std::string pfoListName : {"TrackParticles3D", "ShowerParticles3D"})
    {
        const PfoList *pPfoList(nullptr);

        if (STATUS_CODE_SUCCESS != PandoraContentApi::GetList(*this, pfoListName, pPfoList))
            continue;

        pfoList.insert(pfoList.begin(), pPfoList->begin(), pPfoList->end());
    }
    if (pfoList.empty())
        return STATUS_CODE_SUCCESS;

    // Get PFP->MC mapping
    std::map<const MCParticle *, const ParticleFlowObject *> mcToPfoMap;
    this->GetMCToPfoMap(pCaloHitList, pMCParticleList, pfoList, mcToPfoMap);
    this->ClusterHits(mcToPfoMap);

    return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

void CheatingSplitHitClusteringAlgorithm::ClusterHits(const std::map<const MCParticle *, const ParticleFlowObject *> &mcToPfoMap)
{
    for (const HitType hitType : {TPC_VIEW_U, TPC_VIEW_V, TPC_VIEW_W})
    {
        const CaloHitList *pSplitCaloHitList(nullptr);        
        const std::string splitCaloHitListName(hitType == TPC_VIEW_U ? "NewHitsU" : hitType == TPC_VIEW_V ? "NewHitsV" : "NewHitsW"); 
        if (PandoraContentApi::GetList(*this, splitCaloHitListName, pSplitCaloHitList) != STATUS_CODE_SUCCESS)
            continue;

        for (const CaloHit *const pSplitCaloHit : *pSplitCaloHitList)
        {
            try
            {
                // Get MCParticle associated with this hit
                const MCParticle *const pMCParticle(MCParticleHelper::GetMainMCParticle(pSplitCaloHit));

                // Get the PFO associated with this MCParticle
                const auto iter(mcToPfoMap.find(pMCParticle));
                if (iter == mcToPfoMap.end())
                {
                    std::cout << "Matching pfo not of quality" << std::endl;
                    continue;
                }
                else
                {
                    std::cout << "Matching pfo found" << std::endl;
                }
                const ParticleFlowObject *const pMatchingPfo(iter->second);

                // Add 2D hit to corresponding cluster
                ClusterList clusterList;
                LArPfoHelper::GetClusters(pMatchingPfo, hitType, clusterList);
                if (clusterList.empty())
                {
                    std::cout << "No cluster found for pfo" << std::endl;
                    continue;
                }
                const std::string clusterListName(hitType == TPC_VIEW_U ? "ClustersU" : hitType == TPC_VIEW_V ? "ClustersV" : "ClustersW");
                PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::ReplaceCurrentList<Cluster>(*this, clusterListName));
                PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::AddToCluster(*this, clusterList.front(), pSplitCaloHit));

                // Add associated 3D hit (if it exists)
                const CaloHit *pAssociatedCaloHit3D(nullptr);
                this->GetThreeDHit(pSplitCaloHit, pAssociatedCaloHit3D);

                if (pAssociatedCaloHit3D)
                {
                    ClusterList clusterList3D;
                    LArPfoHelper::GetClusters(pMatchingPfo, TPC_3D, clusterList3D);
                    std::string clusterListName3D(this->GetThreeDClusterListName(pAssociatedCaloHit3D));
                    PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::ReplaceCurrentList<Cluster>(*this, clusterListName3D));
                    PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::AddToCluster(*this, clusterList3D.front(), pAssociatedCaloHit3D));
                }
            }
            catch (StatusCodeException &)
            {
                std::cout << "No MCParticle found for hit" << std::endl;
                continue;
            }
        }
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

void CheatingSplitHitClusteringAlgorithm::GetMCToPfoMap(const CaloHitList *const pCaloHitList, const MCParticleList *const pMCParticleList, 
    const PfoList &pfoList, std::map<const MCParticle *, const ParticleFlowObject *> &mcToPfoMap)
{
    // Folding options - want to fold showers
    LArHierarchyHelper::FoldingParameters foldParameters;
    foldParameters.m_foldToLeadingShowers = true;

    // RecoCriteria - want to catch reconstructed 'non-targets'
    const LArHierarchyHelper::MCHierarchy::ReconstructabilityCriteria recoCriteria(1, 1, 1, true);

    // Matching
    LArHierarchyHelper::MCHierarchy mcHierarchy(recoCriteria);
    LArHierarchyHelper::FillMCHierarchy(*pMCParticleList, *pCaloHitList, foldParameters, mcHierarchy);
    LArHierarchyHelper::RecoHierarchy recoHierarchy;
    LArHierarchyHelper::FillRecoHierarchy(pfoList, foldParameters, recoHierarchy);
    const float m_minCompleteness(0.1f), m_minPurity(0.5f);
    const LArHierarchyHelper::QualityCuts quality(m_minPurity, m_minCompleteness, false);
    LArHierarchyHelper::MatchInfo matchInfo(mcHierarchy, recoHierarchy, quality);
    LArHierarchyHelper::MatchHierarchies(matchInfo);

    // Get hierarchy parents
    MCParticleList nuParticles;
    mcHierarchy.GetRootMCParticles(nuParticles);
    MCParticleVector nuParticlesVec;
    nuParticlesVec.insert(nuParticlesVec.begin(), nuParticles.begin(), nuParticles.end());
    std::sort(nuParticlesVec.begin(), nuParticlesVec.end(), LArMCParticleHelper::SortByMomentum);

    // Get MC->PFO mapping
    for (unsigned int i = 0; i < nuParticlesVec.size(); ++i)
    {
        // ATTN: matches are NOT sorted
        LArHierarchyHelper::MCMatchesVector mcMatchesVec(matchInfo.GetMatches(nuParticlesVec.at(i)));

        for (const LArHierarchyHelper::MCMatches &mcMatches : mcMatchesVec)
        {
            const LArHierarchyHelper::MCHierarchy::Node *pMCNode(mcMatches.GetMC());
            const MCParticle *const pMC(pMCNode->GetMCParticles().front());

            const int nMatches(mcMatches.GetRecoMatches().size());
            if (nMatches == 0) { continue; }

            // Find the best match
            const ParticleFlowObject *pBestMatch(nullptr);
            float bestCompleteness(0.0);
            for (const auto pRecoNode : mcMatches.GetRecoMatches())
            {
                const float thisCompleteness(mcMatches.GetCompleteness(pRecoNode, false));
                if (thisCompleteness > bestCompleteness)
                {
                    bestCompleteness = thisCompleteness;
                    pBestMatch = pRecoNode->GetRecoParticles().front();
                }
            }

            mcToPfoMap.insert(std::make_pair(pMC, pBestMatch));
        }
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

void CheatingSplitHitClusteringAlgorithm::GetThreeDHit(const CaloHit *const pSplitCaloHit2D, const CaloHit *&pAssociatedCaloHit3D)
{
    pAssociatedCaloHit3D = nullptr;

    const CaloHitList *pSplitCaloHitList3D(nullptr);        
    if (PandoraContentApi::GetList(*this, "NewHits3D", pSplitCaloHitList3D) != STATUS_CODE_SUCCESS)
        return;

    if (!pSplitCaloHitList3D || pSplitCaloHitList3D->empty())
        return;

    for (const CaloHit *const pCaloHit3D : *pSplitCaloHitList3D)
    {
        const CaloHit *const pAssociatedCaloHit2D(static_cast<const CaloHit *>(pCaloHit3D->GetParentAddress()));

        if (pAssociatedCaloHit2D == pSplitCaloHit2D)
        {
            pAssociatedCaloHit3D = pCaloHit3D;
            break;
        }
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

std::string CheatingSplitHitClusteringAlgorithm::GetThreeDClusterListName(const CaloHit *const pCaloHit3D)
{
    bool isTargetTrack(false);

    for (const bool isTrack : {true, false})
    {
        const std::string caloHitListName(isTrack ? "TrackCaloHits3D" : "ShowerCaloHits3D");

        const CaloHitList *pCaloHitList(nullptr);
        if (PandoraContentApi::GetList(*this, caloHitListName, pCaloHitList) != STATUS_CODE_SUCCESS)
            continue;   

        if (!pCaloHitList || pCaloHitList->empty())
            continue;

        if (std::find(pCaloHitList->begin(), pCaloHitList->end(), pCaloHit3D) != pCaloHitList->end())
        {
            isTargetTrack = isTrack;
            break;
        }
    }

    return isTargetTrack ? "TrackClusters3D" : "ShowerClusters3D";
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode CheatingSplitHitClusteringAlgorithm::ReadSettings([[maybe_unused]] const TiXmlHandle xmlHandle)
{
    return STATUS_CODE_SUCCESS;
}

} // namespace lar_content

