/**
 *  @file   larpandoracontent/LArThreeDReco/LArHitSplitting/HitSplittingAlgorithm.cc
 *
 *  @brief  Implementation of the HitSplittingAlgorithm class.
 *
 *  $Log: $
 */

#include "Api/PandoraApi.h"

#include "Pandora/AlgorithmHeaders.h"

#include "larpandoracontent/LArHelpers/LArPfoHelper.h"
#include "larpandoracontent/LArHelpers/LArGeometryHelper.h"

#include "larpandoracontent/LArThreeDReco/LArHitSplitting/HitSplittingAlgorithm.h"

using namespace pandora;

namespace lar_content
{

HitSplittingAlgorithm::HitSplittingAlgorithm() :
    m_vertexRegionRadius(5.f),
    m_minWeightForSoleOwnership(0.95f),
    m_minWeightForNewHit(0.02f)
{
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode HitSplittingAlgorithm::Run()
{
    // Get 3D hits (from pfos)
    CaloHitVector caloHits3D;
    this->GetThreeDHits(caloHits3D);

    ///////////////////////////////////////
    PandoraMonitoringApi::SetEveDisplayParameters(this->GetPandora(), true, DETECTOR_VIEW_DEFAULT, -1.f, 1.f, 1.f);
    ///////////////////////////////////////

    CaloHitList newCaloHits3D;
    for (const HitType hitType : {TPC_VIEW_U, TPC_VIEW_V, TPC_VIEW_W})
    {
        CartesianVector nuVertex2D(0.f, 0.f, 0.f);
        if (this->CollectNuVertex(hitType, nuVertex2D) != STATUS_CODE_SUCCESS)
            continue;

        CaloHitVector vertexHits;
        if (this->CollectVertexHits(hitType, nuVertex2D, vertexHits) != STATUS_CODE_SUCCESS)
            continue;

        std::map<const ParticleFlowObject *, CaloHitList> pfoToHitMap;
        this->FillPfoToHitMap(hitType, pfoToHitMap);

        CaloHitList newCaloHits2D;
        for (const CaloHit *const pCaloHit : vertexHits)
        {
            const float totalEnergy(pCaloHit->GetElectromagneticEnergy());
            const MCParticleWeightMap &weightMap(pCaloHit->GetMCParticleWeightMap());

            // Make sure that it has multiple contributions
            if (weightMap.size() < 2)
                continue;

            // Store MCParticles and their associated weights and sort in ascending order by weight
            std::vector<std::pair<const MCParticle *, float>> mcParticleWeightVector;
            for (const auto &[pMC, weight] : weightMap)
                mcParticleWeightVector.emplace_back(pMC, weight);
            std::sort(mcParticleWeightVector.begin(), mcParticleWeightVector.end(),
                [](const auto &lhs, const auto &rhs) { return lhs.second > rhs.second; });

            // Decide whether to split
            const MCParticle *const pDominant(mcParticleWeightVector.front().first);
            const float dominantWeight(mcParticleWeightVector.front().second);
            if (dominantWeight >= m_minWeightForSoleOwnership) { continue; }

            std::cout << "-------------------------------" << std::endl;
            std::cout << "Hit energy before: " << pCaloHit->GetElectromagneticEnergy() << std::endl;

            // Create new hits from 'significant' contributions
            float energyToRemove(0.f);
            MCParticleList contributionsToRemove;
            for (unsigned int i = 0; i < mcParticleWeightVector.size(); ++i)
            {
                const MCParticle *const pContributer(mcParticleWeightVector.at(i).first);
                const float weight(mcParticleWeightVector.at(i).second);

                if (pDominant == pContributer)
                    continue;

                if (weight < m_minWeightForNewHit)
                    break;

                energyToRemove += weight * totalEnergy;
                contributionsToRemove.emplace_back(pContributer);
            }

            // Anything to remove?
            if (contributionsToRemove.empty())
                continue;

            // Remove hit and spacepoint from old cluster
            const CaloHit *pAssociatedCaloHit3D(nullptr);
            this->GetThreeDHit(pCaloHit, caloHits3D, pAssociatedCaloHit3D);
            this->RemoveHitsFromPfo(pCaloHit, pAssociatedCaloHit3D, pfoToHitMap);

            // Create new hits and spacepoints
            for (const MCParticle *const pContributer : contributionsToRemove)
            {
                if (weightMap.find(pContributer) == weightMap.end())
                    throw StatusCodeException(STATUS_CODE_FAILURE);

                const float weight(weightMap.at(pContributer));
                const float hitCharge(weight * totalEnergy);

                const CaloHit *pNewCaloHit2D(nullptr);
                this->CreateTwoDHit(pContributer, pCaloHit, hitCharge, pNewCaloHit2D);
                newCaloHits2D.emplace_back(pNewCaloHit2D);

                if (pAssociatedCaloHit3D)
                {
                    const CaloHit *pNewCaloHit3D(nullptr);
                    this->CreateThreeDHit(pNewCaloHit2D, pAssociatedCaloHit3D, pNewCaloHit3D);
                    const CaloHit *const jam2d(static_cast<const CaloHit *>(pNewCaloHit3D->GetParentAddress()));
                    std::cout << "jam2d " << jam2d << std::endl;
                    newCaloHits3D.emplace_back(pNewCaloHit3D);
                }
            }

            // Modify original hit
            PandoraContentApi::CaloHit::Metadata metadata;
            metadata.m_electromagneticEnergy = totalEnergy - energyToRemove;
            metadata.m_mcParticleWeightMap = MCParticleWeightMap();
            for (const auto &[pMC, weight] : weightMap)
            {
                if (std::find(contributionsToRemove.begin(), contributionsToRemove.end(), pMC) != contributionsToRemove.end())
                    continue;

                const float newWeight = (weight * totalEnergy) / (totalEnergy - energyToRemove);
                metadata.m_mcParticleWeightMap[pMC] = newWeight;
            }
            std::cout << "pCaloHit before: " << pCaloHit << std::endl;
            PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::CaloHit::AlterMetadata(*this, pCaloHit, metadata));
            std::cout << "pCaloHit after: " << pCaloHit << std::endl;
            std::cout << "------- OG hit energy: " << pCaloHit->GetElectromagneticEnergy() << std::endl;
            newCaloHits2D.emplace_back(pCaloHit);
            if (pAssociatedCaloHit3D) { newCaloHits3D.emplace_back(pAssociatedCaloHit3D); }
        }

        if (!newCaloHits2D.empty())
        {
            const std::string newCaloHitListName(hitType == TPC_VIEW_U ? "NewHitsU" : hitType == TPC_VIEW_V ? "NewHitsV" : "NewHitsW");
            PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::SaveList(*this, newCaloHits2D, newCaloHitListName));
        }
    }

    if (!newCaloHits3D.empty())
        PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::SaveList(*this, newCaloHits3D, "NewHits3D"));

    return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

void HitSplittingAlgorithm::CreateTwoDHit(const MCParticle *const pMC, const CaloHit *const pBaseCaloHit2D, const float hitCharge, const CaloHit *&pNewCaloHit2D)
{
    const LArCaloHit *const pLArCaloHit(dynamic_cast<const LArCaloHit *>(pBaseCaloHit2D));
    if (!pLArCaloHit) { throw StatusCodeException(STATUS_CODE_FAILURE); }

    // Create metadata for new hit
    LArHitParameters parameters;
    pLArCaloHit->FillParameters(parameters);
    //metadata.m_pParentAddress = nullptr; (need to add this to the SDK)
    parameters.m_electromagneticEnergy = hitCharge;
    // parameters.m_mcParticleWeightMap = MCParticleWeightMap();
    // parameters.m_mcParticleWeightMap[pContributer] = 1.f;

    PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::CaloHit::Create(*this, parameters, pNewCaloHit2D));

    // Annoying hack, need to modify the parameters object in the SDK
    PandoraContentApi::CaloHit::Metadata metadata;
    metadata.m_mcParticleWeightMap = MCParticleWeightMap();
    metadata.m_mcParticleWeightMap[pMC] = 1.f;
    PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::CaloHit::AlterMetadata(*this, pNewCaloHit2D, metadata));
    std::cout << "------- New hit energy: " << pNewCaloHit2D->GetElectromagneticEnergy() << std::endl;
}

//------------------------------------------------------------------------------------------------------------------------------------------

void HitSplittingAlgorithm::CreateThreeDHit(const CaloHit *const pCaloHit2D, const CaloHit *const pBaseCaloHit3D, const CaloHit *&pNewCaloHit3D)
{
    PandoraContentApi::CaloHit::Parameters parameters;
    parameters.m_positionVector = pBaseCaloHit3D->GetPositionVector();
    parameters.m_hitType = TPC_3D;
    parameters.m_pParentAddress = static_cast<const void *>(pCaloHit2D);

    // TODO Check these parameters, especially new cell dimensions
    parameters.m_cellThickness = pCaloHit2D->GetCellThickness();
    parameters.m_cellGeometry = RECTANGULAR;
    parameters.m_cellSize0 = pCaloHit2D->GetCellLengthScale();
    parameters.m_cellSize1 = pCaloHit2D->GetCellLengthScale();
    parameters.m_cellNormalVector = pCaloHit2D->GetCellNormalVector();
    parameters.m_expectedDirection = pCaloHit2D->GetExpectedDirection();
    parameters.m_nCellRadiationLengths = pCaloHit2D->GetNCellRadiationLengths();
    parameters.m_nCellInteractionLengths = pCaloHit2D->GetNCellInteractionLengths();
    parameters.m_time = pCaloHit2D->GetTime();
    parameters.m_inputEnergy = pCaloHit2D->GetInputEnergy();
    parameters.m_mipEquivalentEnergy = pCaloHit2D->GetMipEquivalentEnergy();
    parameters.m_electromagneticEnergy = pCaloHit2D->GetElectromagneticEnergy();
    parameters.m_hadronicEnergy = pCaloHit2D->GetHadronicEnergy();
    parameters.m_isDigital = pCaloHit2D->IsDigital();
    parameters.m_hitRegion = pCaloHit2D->GetHitRegion();
    parameters.m_layer = pCaloHit2D->GetLayer();
    parameters.m_isInOuterSamplingLayer = pCaloHit2D->IsInOuterSamplingLayer();
    PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::CaloHit::Create(*this, parameters, pNewCaloHit3D));
}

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
        // Only look at reconstructed hits
        if (PandoraContentApi::IsAvailable(*this, pCaloHit)) { continue; }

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

void HitSplittingAlgorithm::GetThreeDHits(CaloHitVector &caloHits3D)
{
    caloHits3D.clear();

    for (const std::string pfoHitListName : {"TrackParticles3D", "ShowerParticles3D"})
    {
        const PfoList *pPfoList(nullptr);
        if (PandoraContentApi::GetList(*this, pfoHitListName, pPfoList) != STATUS_CODE_SUCCESS)
            continue;   

        if (!pPfoList || pPfoList->empty())
            continue;

        for (const ParticleFlowObject *const pPfo : *pPfoList)
        {
            CaloHitList pfoHits3D;
            LArPfoHelper::GetCaloHits(pPfo, TPC_3D, pfoHits3D);
            caloHits3D.insert(caloHits3D.end(), pfoHits3D.begin(), pfoHits3D.end());
        }
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

void HitSplittingAlgorithm::FillPfoToHitMap(const HitType hitType, std::map<const ParticleFlowObject *, CaloHitList> &pfoToHitMap)
{
    pfoToHitMap.clear();

    for (const std::string pfoHitListName : {"TrackParticles3D", "ShowerParticles3D"})
    {
        const PfoList *pPfoList(nullptr);
        if (PandoraContentApi::GetList(*this, pfoHitListName, pPfoList) != STATUS_CODE_SUCCESS)
            continue;   

        if (!pPfoList || pPfoList->empty())
            continue;

        for (const ParticleFlowObject *const pPfo : *pPfoList)
        {
            CaloHitList pfoHits;
            LArPfoHelper::GetCaloHits(pPfo, hitType, pfoHits);
            pfoToHitMap[pPfo] = pfoHits;
        }
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

void HitSplittingAlgorithm::GetThreeDHit(const CaloHit *const pCaloHit, const CaloHitVector &caloHits3D, const CaloHit *&pAssociatedCaloHit3D)
{
    pAssociatedCaloHit3D = nullptr;

    for (const CaloHit *const pCaloHit3D : caloHits3D)
    {
        const CaloHit *const pCaloHit2D(static_cast<const CaloHit *>(pCaloHit3D->GetParentAddress()));
        if (pCaloHit2D == pCaloHit)
        {
            pAssociatedCaloHit3D = pCaloHit3D;
            break;
        }
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

std::string HitSplittingAlgorithm::GetThreeDClusterListName(const CaloHit *const pCaloHit3D)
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

void HitSplittingAlgorithm::RemoveHitsFromPfo(const CaloHit *const pCaloHit2D, const CaloHit *const pCaloHit3D, std::map<const ParticleFlowObject *, CaloHitList> &pfoToHitMap)
{
    const ParticleFlowObject *pPfoToModify(nullptr);

    for (const auto &[pPfo, hitList] : pfoToHitMap)
    {
        if (std::find(hitList.begin(), hitList.end(), pCaloHit2D) != hitList.end())
        {
            pPfoToModify = pPfo;    
            break;
        }
    }

    if (!pPfoToModify)
        return;

    ClusterList clusterList2D;
    const HitType hitType(pCaloHit2D->GetHitType());
    LArPfoHelper::GetClusters(pPfoToModify, hitType, clusterList2D);
    const std::string clusterListName(hitType == TPC_VIEW_U ? "ClustersU" : hitType == TPC_VIEW_V ? "ClustersV" : "ClustersW");
    PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::ReplaceCurrentList<Cluster>(*this, clusterListName));
    PandoraContentApi::RemoveFromCluster(*this, clusterList2D.front(), pCaloHit2D);

    if (pCaloHit3D)
    {
        ClusterList clusterList3D;
        LArPfoHelper::GetClusters(pPfoToModify, TPC_3D, clusterList3D);
        std::string clusterListName3D(this->GetThreeDClusterListName(pCaloHit3D));
        PANDORA_THROW_RESULT_IF(STATUS_CODE_SUCCESS, !=, PandoraContentApi::ReplaceCurrentList<Cluster>(*this, clusterListName3D));
        PandoraContentApi::RemoveFromCluster(*this, clusterList3D.front(), pCaloHit3D);
    }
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

