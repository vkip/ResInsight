/////////////////////////////////////////////////////////////////////////////////
//
//  Copyright (C) 2026-     Equinor ASA
//
//  ResInsight is free software: you can redistribute it and/or modify
//  it under the terms of the GNU General Public License as published by
//  the Free Software Foundation, either version 3 of the License, or
//  (at your option) any later version.
//
//  ResInsight is distributed in the hope that it will be useful, but WITHOUT ANY
//  WARRANTY; without even the implied warranty of MERCHANTABILITY or
//  FITNESS FOR A PARTICULAR PURPOSE.
//
//  See the GNU General Public License at <http://www.gnu.org/licenses/gpl.html>
//  for more details.
//
/////////////////////////////////////////////////////////////////////////////////

#include "RimcCellFilterCollection.h"

#include "Rim3dView.h"
#include "RimCellFilterCollection.h"
#include "RimCellRangeFilter.h"
#include "Polygons/RimPolygon.h"
#include "RimPolygonFilter.h"

#include "cafPdmFieldScriptingCapability.h"

CAF_PDM_OBJECT_METHOD_SOURCE_INIT( RimCellFilterCollection, RimcCellFilterCollection_addPolygonFilter, "AddPolygonFilter" );

//--------------------------------------------------------------------------------------------------
///
//--------------------------------------------------------------------------------------------------
RimcCellFilterCollection_addPolygonFilter::RimcCellFilterCollection_addPolygonFilter( caf::PdmObjectHandle* self )
    : caf::PdmObjectCreationMethod( self )
{
    CAF_PDM_InitObject( "Add Polygon Filter", "", "", "Add a polygon filter for a polygon: cells whose centre is inside it, at any depth" );

    CAF_PDM_InitScriptableFieldNoDefault( &m_polygon, "Polygon", "Polygon" );
}

//--------------------------------------------------------------------------------------------------
///
//--------------------------------------------------------------------------------------------------
std::expected<caf::PdmObjectHandle*, QString> RimcCellFilterCollection_addPolygonFilter::execute()
{
    auto* collection = self<RimCellFilterCollection>();
    if ( !collection ) return std::unexpected( QString( "Self is not a cell filter collection" ) );
    if ( !m_polygon() ) return std::unexpected( QString( "No polygon given" ) );

    auto* view = collection->firstAncestorOrThisOfType<Rim3dView>();
    if ( !view ) return std::unexpected( QString( "The cell filter collection is not in a view" ) );

    auto* filter = collection->addNewPolygonFilter( view->ownerCase(), m_polygon() );
    if ( !filter ) return std::unexpected( QString( "Failed to create polygon filter" ) );

    filter->setPolygonFilterMode( RimPolygonFilter::PolygonFilterModeType::DEPTH_Z, RimPolygonFilter::PolygonIncludeType::CENTER );
    filter->updateConnectedEditors();
    filter->triggerFilterChanged();
    return filter;
}

//--------------------------------------------------------------------------------------------------
///
//--------------------------------------------------------------------------------------------------
QString RimcCellFilterCollection_addPolygonFilter::classKeywordReturnedType() const
{
    return RimPolygonFilter::classKeywordStatic();
}

CAF_PDM_OBJECT_METHOD_SOURCE_INIT( RimCellFilterCollection, RimcCellFilterCollection_addRangeFilter, "AddRangeFilter" );

//--------------------------------------------------------------------------------------------------
///
//--------------------------------------------------------------------------------------------------
RimcCellFilterCollection_addRangeFilter::RimcCellFilterCollection_addRangeFilter( caf::PdmObjectHandle* self )
    : caf::PdmObjectCreationMethod( self )
{
    CAF_PDM_InitObject( "Add Range Filter", "", "", "Add an IJK range filter (one-based indices; -1 for the whole grid)" );

    CAF_PDM_InitScriptableFieldNoDefault( &m_name, "Name", "Name" );
    CAF_PDM_InitScriptableField( &m_startI, "StartI", -1, "Start I" );
    CAF_PDM_InitScriptableField( &m_startJ, "StartJ", -1, "Start J" );
    CAF_PDM_InitScriptableField( &m_startK, "StartK", -1, "Start K" );
    CAF_PDM_InitScriptableField( &m_cellCountI, "CellCountI", -1, "Cell Count I" );
    CAF_PDM_InitScriptableField( &m_cellCountJ, "CellCountJ", -1, "Cell Count J" );
    CAF_PDM_InitScriptableField( &m_cellCountK, "CellCountK", -1, "Cell Count K" );
}

//--------------------------------------------------------------------------------------------------
///
//--------------------------------------------------------------------------------------------------
std::expected<caf::PdmObjectHandle*, QString> RimcCellFilterCollection_addRangeFilter::execute()
{
    auto* collection = self<RimCellFilterCollection>();
    if ( !collection ) return std::unexpected( QString( "Self is not a cell filter collection" ) );

    auto* view = collection->firstAncestorOrThisOfType<Rim3dView>();
    if ( !view ) return std::unexpected( QString( "The cell filter collection is not in a view" ) );

    auto* filter = collection->addNewCellRangeFilter( view->ownerCase(), 0 );
    if ( !filter ) return std::unexpected( QString( "Failed to create range filter" ) );

    if ( !m_name().isEmpty() ) filter->setName( m_name() );
    if ( m_startI() > 0 ) filter->startIndexI = m_startI();
    if ( m_startJ() > 0 ) filter->startIndexJ = m_startJ();
    if ( m_startK() > 0 ) filter->startIndexK = m_startK();
    if ( m_cellCountI() > 0 ) filter->cellCountI = m_cellCountI();
    if ( m_cellCountJ() > 0 ) filter->cellCountJ = m_cellCountJ();
    if ( m_cellCountK() > 0 ) filter->cellCountK = m_cellCountK();

    filter->updateConnectedEditors();
    filter->triggerFilterChanged();
    return filter;
}

//--------------------------------------------------------------------------------------------------
///
//--------------------------------------------------------------------------------------------------
QString RimcCellFilterCollection_addRangeFilter::classKeywordReturnedType() const
{
    return RimCellRangeFilter::classKeywordStatic();
}
