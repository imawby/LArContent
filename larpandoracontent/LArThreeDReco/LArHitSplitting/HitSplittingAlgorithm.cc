/**
 *  @file   larpandoracontent/LArThreeDReco/LArHitSplitting/HitSplittingAlgorithm.cc
 *
 *  @brief  Implementation of the HitSplittingAlgorithm class.
 *
 *  $Log: $
 */

#include "Api/PandoraApi.h"

#include "Pandora/AlgorithmHeaders.h"

#include "larpandoracontent/LArHelpers/LArGeometryHelper.h"

#include "larpandoracontent/LArThreeDReco/LArHitSplitting/HitSplittingAlgorithm.h"

using namespace pandora;

namespace lar_content
{

HitSplittingAlgorithm::HitSplittingAlgorithm() :
    m_vertexRegionRadius(5.f),
    m_minWeightForSoleOwnership(0.95f)
{
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode HitSplittingAlgorithm::Run()
{
    PandoraMonitoringApi::SetEveDisplayParameters(this->GetPandora(), true, DETECTOR_VIEW_DEFAULT, -1.f, 1.f, 1.f);

    for (const HitType hitType : {TPC_VIEW_U, TPC_VIEW_V, TPC_VIEW_W})
    {
        CartesianVector nuVertex2D(0.f, 0.f, 0.f);
        if (this->CollectNuVertex(hitType, nuVertex2D) != STATUS_CODE_SUCCESS)
            continue;

        CaloHitVector vertexHits;
        if (this->CollectVertexHits(hitType, nuVertex2D, vertexHits) != STATUS_CODE_SUCCESS)
            continue;

        CaloHitList newCaloHits;
        ///////////////////////////////////////
        CaloHitList dominantHits;
        for (const CaloHit *const pCaloHit : vertexHits)
        {
            const MCParticleWeightMap &weightMap(pCaloHit->GetMCParticleWeightMap());

            // Make sure that it has multiple contributions
            if (weightMap.size() < 2)
                continue;

            // Store MCParticles and their associated weights and sort in ascending order by weight
            std::vector<std::pair<const MCParticle *, float>> mcParticleWeightVector;
            for (const auto &[pMC, weight] : weightMap)
                mcParticleWeightVector.emplace_back(pMC, weight);
            std::sort(mcParticleWeightVector.begin(), mcParticleWeightVector.end(),
                [](const auto &lhs, const auto &rhs) { return lhs.second < rhs.second; });

            // Decide whether to split
            [[maybe_unused]] const MCParticle *const pDominant(mcParticleWeightVector.front().first);
            const float dominantWeight(mcParticleWeightVector.front().second);
            if (dominantWeight >= m_minWeightForSoleOwnership) { continue; }

            std::cout << "-------------------------------" << std::endl;
            std::cout << "Hit energy before: " << pCaloHit->GetElectromagneticEnergy() << std::endl;

            // Create new hits from 'significant' contributions
            float energyToRemove(0.f);
            for (unsigned int i = 0; i < mcParticleWeightVector.size(); ++i)
            {
                const float weight(mcParticleWeightVector.at(i).second);
                if (weight < m_minWeightForNewHit)
                    break;

                // Create metadata for new hit
                const LArCaloHit *const pLArHit(dynamic_cast<const LArCaloHit *>(pCaloHit));
                if (!pLArHit) { continue; }
                LArHitParameters parameters;
                pLArHit->FillParameters(parameters);
                // new contribution map
                parameters.m_electromagneticEnergy = pCaloHit->GetElectromagneticEnergy() * weight;
                energyToRemove += pCaloHit->GetElectromagneticEnergy() * weight;

                const CaloHit *pNewCaloHit(nullptr);
                PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::CaloHit::Create(*this, parameters, pNewCaloHit));
                newCaloHits.emplace_back(pNewCaloHit);
                std::cout << "------- New hit energy: " << pNewCaloHit->GetElectromagneticEnergy() << std::endl;
            }

            // Modify charge of original hit
            PandoraContentApi::CaloHit::Metadata metadata;
            metadata.m_electromagneticEnergy = pCaloHit->GetElectromagneticEnergy() - energyToRemove;
            PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::CaloHit::AlterMetadata(*this, pCaloHit, metadata));

            std::cout << "Hit energy after: " << pCaloHit->GetElectromagneticEnergy() << std::endl;

            dominantHits.push_back(pCaloHit);
        }

        std::cout << "nDominantHits: " << dominantHits.size() << std::endl;
        if (!dominantHits.empty())
        {
            PandoraMonitoringApi::VisualizeCaloHits(this->GetPandora(), &dominantHits, "DominantHits", BLUE);
            PandoraMonitoringApi::ViewEvent(this->GetPandora());
        }
        ///////////////////////////////////////

        if (!newCaloHits.empty())
        {
            PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::SaveList(*this, newCaloHits, "NewHitsU"));
        }


        break;
    }

    return STATUS_CODE_SUCCESS;
}

   
    // float                   m_x0;                       ///< For LArTPC usage, the x-coordinate shift associated with a drift time t0 shift, units mm
    // InputUInt               m_pseudoLayer;              ///< The pseudo layer to which the calo hit has been assigned
    // float                   m_cellLengthScale;          ///< Typical length scale [pointing: measured at cell mid-point, rectangular: std::sqrt(cellSize0 * cellSize1), units mm ]
    // bool                    m_isPossibleMip;            ///< Whether the calo hit is a possible mip hit
    // bool                    m_isIsolated;               ///< Whether the calo hit is isolated
    // bool                    m_isAvailable;              ///< Whether the calo hit is available to be added to a cluster
    // float                   m_weight;                   ///< The calo hit weight, which may not be unity if the hit has been fragmented
    // MCParticleWeightMap     m_mcParticleWeightMap;      ///< The mc particle weight map
    // const void             *m_pParentAddress;           ///< The address of the parent calo hit in the user framework





    // // ATTN Set the parent address to the original owner of the calo hit
    // parameters.m_pParentAddress = static_cast<const void *>(this);
    // parameters.m_larTPCVolumeId = this->GetLArTPCVolumeId();
    // parameters.m_daughterVolumeId = this->GetDaughterVolumeId();
    // parameters.m_channelId = this->GetChannelId();
    // parameters.m_hitScores = this->GetHitScores();
    // parameters.m_hitScoreLabels = this->GetHitScoreLabels();

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode HitSplittingAlgorithm::CollectNuVertex(const HitType hitType, CartesianVector &nuVertex2D)
{
    const VertexList *pVertexList(nullptr);
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, m_nuVertexListName, pVertexList));

    if (!pVertexList || pVertexList->empty())
        return STATUS_CODE_NOT_INITIALIZED;

    const CartesianVector nuVertex3D(pVertexList->front()->GetPosition());
    nuVertex2D = LArGeometryHelper::ProjectPosition(this->GetPandora(), nuVertex3D, hitType);

    return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode HitSplittingAlgorithm::CollectVertexHits(const HitType hitType, const CartesianVector &nuVertex2D, CaloHitVector &vertexHits)
{
    const CaloHitList *pCaloHitList(nullptr);
    const std::string caloHitListName(hitType == TPC_VIEW_U ? m_caloHitListNameU : hitType == TPC_VIEW_V ? m_caloHitListNameV : m_caloHitListNameW);
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::GetList(*this, caloHitListName, pCaloHitList));

    if (!pCaloHitList || pCaloHitList->empty())
        return STATUS_CODE_NOT_INITIALIZED;

    CaloHitVector allCaloHitVector(pCaloHitList->begin(), pCaloHitList->end());
    std::sort(allCaloHitVector.begin(), allCaloHitVector.end(),
    [&nuVertex2D](const CaloHit *const pCaloHit1, const CaloHit *const pCaloHit2)
    {
        return (pCaloHit1->GetPositionVector() - nuVertex2D).GetMagnitudeSquared() <
               (pCaloHit2->GetPositionVector() - nuVertex2D).GetMagnitudeSquared();
    });

    for (const CaloHit *const pCaloHit : allCaloHitVector)
    {
        const float sepSq((pCaloHit->GetPositionVector() - nuVertex2D).GetMagnitudeSquared());

        if (sepSq < m_vertexRegionRadiusSq)
            vertexHits.push_back(pCaloHit);
        else
            break;
    }

    if (vertexHits.empty())
        return STATUS_CODE_NOT_FOUND;

    return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode HitSplittingAlgorithm::ReadSettings([[maybe_unused]] const TiXmlHandle xmlHandle)
{
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadValue(xmlHandle, "CaloHitListNameU", m_caloHitListNameU));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadValue(xmlHandle, "CaloHitListNameV", m_caloHitListNameV));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadValue(xmlHandle, "CaloHitListNameW", m_caloHitListNameW));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadValue(xmlHandle, "NuVertexListName", m_nuVertexListName));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "VertexRegionRadius", m_vertexRegionRadius));
    m_vertexRegionRadiusSq = m_vertexRegionRadius * m_vertexRegionRadius;
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MinWeightForSoleOwnership", m_minWeightForSoleOwnership));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "MinWeightForNewHit", m_minWeightForNewHit));

    return STATUS_CODE_SUCCESS;
}

} // namespace lar_content

