# -*- coding: utf-8 -*-
import arcpy
import numpy as np
import pandas as pd
import os
import re
import requests

import arcpy_extras
import census
import model

_KEY_CACHE = {}
_CENSUS_KEY_PATTERN = re.compile(r"^[0-9a-fA-F]{40}$")

class Toolbox:
    def __init__(self):
        """Define the toolbox (the name of the toolbox is the name of the
        .pyt file)."""
        self.label = "Rate Stabilizing Toolbox"
        self.alias = "RST"

        # List of tool classes associated with this toolbox
        self.tools = [RST, IDP, CDR]


class RST:
    def __init__(self):
        """Define the tool (tool name is the name of the class)."""
        self.label = "Rate Stabilizing Tool"
        self.description = "Accurate and precise estimates of local-level epidemiologic measures are critical to informing policy and program decisions, but they often require advanced statistical knowledge, programming/coding skills, and extensive computing power. In response, we developed the Rate Stabilizing Tool (RST), an ArcGIS-based tool that enables users to input their own record-level data to generate more reliable age-standardized measures of chronic disease (eg, prevalence rates, mortality rates) or other population health outcomes at the county or census tract levels. The RST uses 2 forms of empirical Bayesian modeling (nonspatial and spatial) to estimate age-standardized rates and 95% credible intervals for user-specified geographic units. The RST also provides indicators of the reliability of point estimates. In addition to reviewing the RST’s statistical techniques, we present results from a simulation study that illustrates the key benefit of smoothing. We demonstrate the dramatic reduction in root mean-squared error (rMSE), indicating a better compromise between accuracy and stability for both smoothing approaches relative to the unsmoothed estimates. Finally, we provide an example of the RST’s use. This example uses heart disease mortality data for North Carolina census tracts to map the RST output, including reliability of estimates, and demonstrates a subsequent statistical test."

    def getParameterInfo(self):
        """Define the tool parameters."""

        param_data_table = arcpy.Parameter(
            displayName="Input Table",
            name="InputTable",
            datatype="GPTableView",
            parameterType="Required",
            direction="Input"
        )

        param_data_fields = arcpy.Parameter(
            displayName="Input Table Fields",
            name="InputTableFields",
            datatype="GPValueTable",
            parameterType="Required",
            direction="Input"
        )
        param_data_fields.parameterDependencies = [param_data_table.name]
        param_data_fields.columns = [['Field', 'Region ID'], ['Field', 'Event Count'], ['Field', 'Population Count']]
        param_data_fields.controlCLSID = '{1A1CA7EC-A47A-4187-A15C-6EDBA4FE0CF7}'

        param_feature = arcpy.Parameter(
            displayName="Input Feature",
            name="InputFeature",
            datatype="GPFeatureLayer",
            parameterType="Required",
            direction="Input"
        )
        param_feature.filter.list = ["Polygon"]

        param_feature_field = arcpy.Parameter(
            displayName="Input Feature Field",
            name="InputFeatureField",
            datatype="GPValueTable",
            parameterType="Required",
            direction="Input"
        )
        param_feature_field.parameterDependencies = [param_feature.name]
        param_feature_field.columns = [['Field', 'Region ID']]
        param_feature_field.controlCLSID = '{1A1CA7EC-A47A-4187-A15C-6EDBA4FE0CF7}'

        param_out_table = arcpy.Parameter(
            displayName="Output Table",
            name="OutputTable",
            datatype="GPTableView",
            parameterType="Required",
            direction="Output"
        )

        param_age_grp_field = arcpy.Parameter(
            displayName="Age Group Field",
            name="AgeGroupField",
            datatype="Field",
            parameterType="Optional",
            direction="Input",
            category="Age Standardization (optional)"
        )
        param_age_grp_field.parameterDependencies = [param_data_table.name]

        param_std_pop_yr = arcpy.Parameter(
            displayName="Standard Population Year",
            name="StandardPopulationYear",
            datatype="GPString",
            parameterType="Optional",
            direction="Input",
            category="Age Standardization (optional)"
        )
        param_std_pop_yr.filter.list = ["2000", "2010"]

        param_age_std_groups = arcpy.Parameter(
            displayName="Standardized Age Groups",
            name="StandardizedAgeGroups",
            datatype="GPValueTable",
            parameterType="Optional",
            direction="Input",
            category="Age Standardization (optional)"
        )
        param_age_std_groups.columns = [['String', 'Lower age value'], ['String', 'Upper age value']]
        param_age_std_groups.filters[0].type = "ValueList"
        param_age_std_groups.filters[0].list = ["0", "5", "15", "25", "35", "45", "55", "65", "75"]
        param_age_std_groups.filters[1].type = "ValueList"
        param_age_std_groups.filters[1].list = ["14", "24", "34", "44", "54", "64", "74", "84", "up"]
        
        param_input_adjacency_table = arcpy.Parameter(
            displayName="Input Adjacency Table",
            name="InputAdjacencyTable",
            datatype="GPTableView",
            parameterType="Optional",
            direction="Input",
            category="Adjacency (Optional)"
        )

        param_input_adjacency_fields = arcpy.Parameter(
            displayName="Input Adjacency Table Fields",
            name="InputAdjacencyTableFields",
            datatype="GPValueTable",
            parameterType="Optional",
            direction="Input",
            category="Adjacency (Optional)"
        )
        param_input_adjacency_fields.parameterDependencies = [param_input_adjacency_table.name]
        param_input_adjacency_fields.columns = [['Field', 'Source Region ID'], ['Field', 'Neighbor Region ID']]
        param_input_adjacency_fields.controlCLSID = '{1A1CA7EC-A47A-4187-A15C-6EDBA4FE0CF7}'

        params_add = arcpy.Parameter(
            displayName="Additional Options",
            name="AdditionalOptions",
            datatype="GPValueTable",
            parameterType="Required",
            direction="Input"
        )
        params_add.columns = [['Double', 'Credible Level'], ['Long', 'Rate Per'], ['Long', 'Number of Years'], ['String', 'Iteration Length']]
        params_add.values = [[0.95, 100_000, 1, "Low"]]
        params_add.filters[0].type = "ValueList"
        params_add.filters[0].list = [0.90, 0.95, 0.99]
        params_add.filters[3].type = "ValueList"
        params_add.filters[3].list = ["Low", "Medium", "High"]
        params_add.controlCLSID = '{1A1CA7EC-A47A-4187-A15C-6EDBA4FE0CF7}'

        params = [
            param_data_table,
            param_data_fields,
            param_feature,
            param_feature_field,
            params_add,
            param_out_table,
            param_age_grp_field,
            param_std_pop_yr,
            param_age_std_groups,
            param_input_adjacency_table,
            param_input_adjacency_fields
        ]
        return params

    def isLicensed(self):
        """Set whether the tool is licensed to execute."""
        return True

    def updateParameters(self, parameters):
        """Modify the values and properties of parameters before internal
        validation is performed.  This method is called whenever a parameter
        has been changed."""

        data_url = parameters[0]
        data_fields = parameters[1]
        feature_url = parameters[2]
        feature_fields = parameters[3]
        additional_opt = parameters[4]
        estimates_out = parameters[5]
        data_ageGrp_id = parameters[6]
        std_pop_yr = parameters[7]
        age_std_groups = parameters[8]
        adjacency_url = parameters[9]
        adjacency_fields = parameters[10]

        # Restrict age groups to only those present within data
        data_ageGrp_info = arcpy_extras.get_fieldInfo(
            data_url.valueAsText, data_ageGrp_id.valueAsText
        )
        if data_ageGrp_info.exists and data_ageGrp_info.list:
            ageGrp_unique = list(set(data_ageGrp_info.list))

            grp_notValid = [
                group
                for group in ageGrp_unique
                if group not in census.constants.AGE_GROUPS
            ]

            if len(grp_notValid) == 0 and len(ageGrp_unique) > 1:
                lvs = sorted([
                    int(group.split("-")[0])
                    for group in ageGrp_unique
                    if group != "85up"
                ])
                uvs = sorted([
                    int(group.split("-")[1]) if group != "85up" else 85
                    for group in ageGrp_unique
                ])
                if len(lvs) > 1 and len(uvs) > 1:
                    age_std_groups.filters[0].list = [str(lv) for lv in lvs[:-1]]
                    age_std_groups.filters[1].list = [
                        "up" if uv == 85 else str(uv) for uv in uvs[1:]
                    ]

        return

    def updateMessages(self, parameters):
        """Modify the messages created by internal validation for each tool
        parameter. This method is called after internal validation."""

        data_url = parameters[0]
        data_fields = parameters[1]
        feature_url = parameters[2]
        feature_fields = parameters[3]
        additional_opt = parameters[4]
        estimates_out = parameters[5]
        data_ageGrp_id = parameters[6]
        std_pop_yr = parameters[7]
        age_std_groups = parameters[8]
        adjacency_url = parameters[9]
        adjacency_fields = parameters[10]

        data_fields_name = arcpy_extras.get_valueTableValues(data_fields)[0]
        data_region_info = arcpy_extras.get_fieldInfo(
            data_url.valueAsText, data_fields_name[0]
        )
        data_event_info = arcpy_extras.get_fieldInfo(
            data_url.valueAsText, data_fields_name[1]
        )
        data_pop_info = arcpy_extras.get_fieldInfo(
            data_url.valueAsText, data_fields_name[2]
        )
        data_ageGrp_info = arcpy_extras.get_fieldInfo(
            data_url.valueAsText, data_ageGrp_id.valueAsText
        )
        feature_fields_name = arcpy_extras.get_valueTableValues(feature_fields)[0]
        feature_region_info = arcpy_extras.get_fieldInfo(
            feature_url.valueAsText, feature_fields_name[0]
        )
        age_std_groups_vals = arcpy_extras.get_valueTableValues(age_std_groups)
        additional_opt_vals = arcpy_extras.get_valueTableValues(additional_opt)[0]
        adjacency_fields_name = arcpy_extras.get_valueTableValues(adjacency_fields)[0]
        adjacency_source_info = arcpy_extras.get_fieldInfo(
            adjacency_url.valueAsText, adjacency_fields_name[0]
        )
        adjacency_neighbor_info = arcpy_extras.get_fieldInfo(
            adjacency_url.valueAsText, adjacency_fields_name[1]
        )

        # Tell user high
        if len(additional_opt_vals) > 3 and additional_opt_vals[3] in ["Medium", "High"]:
            additional_opt.setWarningMessage(
                "Medium and high iteration settings can take 10+ minutes on large datasets (1,000+ records)."
            )

        # Check if all fields are filled in for age standardization
        if data_ageGrp_info.name is None and (std_pop_yr.valueAsText is not None or age_std_groups.valueAsText is not None):
            arcpy_extras.set_parameterRequired(data_ageGrp_id)
        if std_pop_yr.valueAsText is None and (data_ageGrp_info.name is not None or age_std_groups.valueAsText is not None):
            arcpy_extras.set_parameterRequired(std_pop_yr)
        if age_std_groups.valueAsText is None and (data_ageGrp_info.name is not None or std_pop_yr.valueAsText is not None):
            arcpy_extras.set_valueTableRequired(age_std_groups)

        if adjacency_url.valueAsText is None and adjacency_fields.valueAsText is not None:
            arcpy_extras.set_parameterRequired(adjacency_url)
        if adjacency_fields.valueAsText is None and adjacency_url.valueAsText is not None:
            arcpy_extras.set_valueTableRequired(adjacency_fields)

        # Check for Nulls
        if data_region_info.exists and None in data_region_info.list:
            err = "Input Table Region ID Field must not contain Null values. See "
            err += arcpy_extras.row_string([i for i, elem in enumerate(data_region_info.list) if elem is None]) + "."
            data_fields.setErrorMessage(err)
        if data_event_info.exists and None in data_event_info.list:
            err = "Input Table Event Count Field must not contain Null values. See "
            err += arcpy_extras.row_string([i for i, elem in enumerate(data_event_info.list) if elem is None]) + "."
            data_fields.setErrorMessage(err)
        if data_pop_info.exists and None in data_pop_info.list:
            err = "Input Table Population Count Field must not contain Null values. See "
            err += arcpy_extras.row_string([i for i, elem in enumerate(data_pop_info.list) if elem is None]) + "."
            data_fields.setErrorMessage(err)
        if data_ageGrp_info.exists and None in data_ageGrp_info.list:
            err = "Age Group Field must not contain Null values. See "
            err += arcpy_extras.row_string([i for i, elem in enumerate(data_ageGrp_info.list) if elem is None]) + "."
            data_fields.setErrorMessage(err)
        if feature_region_info.exists and None in feature_region_info.list:
            err = "Input Feature Region ID Field must not contain Null values. See "
            err += arcpy_extras.row_string([i for i, elem in enumerate(feature_region_info.list) if elem is None]) + "."
            data_fields.setErrorMessage(err)
        if adjacency_source_info.exists and None in adjacency_source_info.list:
            err = "Input Adjacency Table Source Region ID Field must not contain Null values. See "
            err += arcpy_extras.row_string([i for i, elem in enumerate(adjacency_source_info.list) if elem is None]) + "."
            adjacency_fields.setErrorMessage(err)
        if adjacency_neighbor_info.exists and None in adjacency_neighbor_info.list:
            err = "Input Adjacency Table Neighbor Region ID Field must not contain Null values. See "
            err += arcpy_extras.row_string([i for i, elem in enumerate(adjacency_neighbor_info.list) if elem is None]) + "."
            adjacency_fields.setErrorMessage(err)
        
        # Check for data types
        if data_region_info.exists and data_region_info.type not in ["SmallInteger", "Integer", "BigInteger", "String"]:
            data_fields.setErrorMessage("Input Table Region ID Field must be of type Integer or String.")
        if data_event_info.exists and data_event_info.type not in ["SmallInteger", "Integer", "BigInteger"]:
            data_fields.setErrorMessage("Input Table Event Count Field must be of type Integer.")
        if data_pop_info.exists and data_pop_info.type not in ["SmallInteger", "Integer", "BigInteger"]:
            data_fields.setErrorMessage("Input Table Population Count Field must be of type Integer.")
        if data_ageGrp_info.exists and data_ageGrp_info.type not in ["String"]:
            data_ageGrp_id.setErrorMessage("Age Group Field must be of type String.")
        if feature_region_info.exists and feature_region_info.type not in ["SmallInteger", "Integer", "BigInteger", "String"]:
            feature_fields.setErrorMessage("Input Feature Region ID Field must be of type Integer or String.")

        # Check if Output Table exists
        if arcpy_extras.exists(estimates_out.valueAsText):
            estimates_out.setErrorMessage("Output Table already exists")

        # Check if Region IDs are repeated when age is adjusted for
        if (not data_ageGrp_info.exists and data_region_info.exists and 
            not data_fields.hasError() and 
            len(data_region_info.list) != len(set(data_region_info.list))):
            data_fields.setWarningMessage("Repeated Input Table Region IDs are detected. Population Counts will be aggregated to totals.")

        # Warn if Event Count >= Population Count
        if data_pop_info.exists and data_event_info.exists and not data_fields.hasError():
            gte100_rate_rows = [i for i, nevents in enumerate(data_event_info.list) if nevents >= data_pop_info.list[i]]
            if gte100_rate_rows:
                err = "Input Table Event Count is greater than or equal to Input Table Population Count at "
                err += arcpy_extras.row_string(gte100_rate_rows) + "."
                data_fields.setErrorMessage(err)

        if (data_region_info.exists and feature_region_info.exists and 
            not data_fields.hasError() and not feature_fields.hasError()):
            # Check if Region ID types are the same
            if data_region_info.type != feature_region_info.type:
                feature_fields.setErrorMessage("Input Feature Region ID Field type must match Input Table Region ID Field type.")
            else:
                # Check if Data contains Region IDs not present in Feature
                data_only_regions = set(data_region_info.list) - set(feature_region_info.list)
                if len(data_only_regions) != 0:
                    err = "Input Table Region ID Field must only contain values present in Input Feature Region ID Field. See "
                    err += arcpy_extras.row_string([i for i, elem in enumerate(data_region_info.list) if elem not in feature_region_info.list]) + "."
                    data_fields.setErrorMessage(err)
                # Check if Feature contains Region IDs not present in Data
                feature_only_regions = set(feature_region_info.list) - set(data_region_info.list)
                if len(feature_only_regions) != 0:
                    err = "Input Feature Region ID Field must only contain values present in Input Table Region ID Field. See "
                    err += arcpy_extras.row_string([i for i, elem in enumerate(feature_region_info.list) if elem not in data_region_info.list]) + "."
                    feature_fields.setErrorMessage(err)
        
        if (data_ageGrp_info.exists and not data_ageGrp_id.hasError() and 
            data_event_info.exists and not data_fields.hasError()):
            totals = {}
            for age_group, n in zip(data_ageGrp_info.list, data_event_info.list):
                totals[age_group] = totals.get(age_group, 0) + n

            zeros_even_age_groups = [age_group for age_group, n in totals.items() if n == 0]
            if zeros_even_age_groups:
                err = "All Age Groups must have at least one event within them. See "
                err += ", "", ".join(zeros_even_age_groups)
                data_ageGrp_id.setErrorMessage(err)
            
        if data_ageGrp_info.exists and not data_ageGrp_id.hasError():
            ageGrp_unique = list(set(data_ageGrp_info.list))
            ageGrp_invalid = [group for group in ageGrp_unique if group not in census.constants.AGE_GROUPS]
            # Check if there are any invalid age groups
            if len(ageGrp_invalid) != 0:
                err = "Age Group Field must not contain an invalid age group. See "
                err += arcpy_extras.row_string([i for i, elem in enumerate(data_ageGrp_info.list) if elem not in census.constants.AGE_GROUPS]) + "."
                data_ageGrp_id.setErrorMessage(err)
            elif data_region_info.exists:
                ageGrp_dict = {}
                for i, region in enumerate(data_region_info.list):
                    ageGrp_dict.setdefault(region, []).append(data_ageGrp_info.list[i])
                regions_ageGrp_nunique = [len(set(ageGrp_dict[region])) for region in ageGrp_dict]
                regions_ageGrp_n = [len(ageGrp_dict[region]) for region in ageGrp_dict]
                # Check if there duplicate age groups
                if regions_ageGrp_nunique != regions_ageGrp_n:
                    data_ageGrp_id.setErrorMessage("All Regions must not have any duplicate Age Groups.")
                # Check if there missing age groups
                elif len(set(regions_ageGrp_n)) != 1:
                    data_ageGrp_id.setErrorMessage("All Regions must have the same Age Groups.")

        if (feature_region_info.exists and not feature_fields.hasError() and 
            len(feature_region_info.list) != len(set(feature_region_info.list))):
            seen = set()
            dup_rows = [i for i, x in enumerate(feature_region_info.list) if x in seen or seen.add(x)]
            err = "Input Feature Region ID Field must not contain duplicate values. See "
            err += arcpy_extras.row_string(dup_rows) + "."
            feature_fields.setErrorMessage(err)

        # Check for duplicate standardized age groups
        age_std_groups_vals = [tuple(group) for group in age_std_groups_vals]
        if len(set(age_std_groups_vals)) != len(age_std_groups_vals):
            age_std_groups.setErrorMessage("Standardized Age Groups must not be repeated.")

        if (feature_region_info.exists and not feature_fields.hasError() and 
            adjacency_source_info.exists and adjacency_neighbor_info.exists):
            if adjacency_source_info.type != feature_region_info.type:
                adjacency_fields.setErrorMessage("Input Adjacency Table Source Region ID Field type must match Input Feature Region ID Field type.")
            elif adjacency_neighbor_info.type != feature_region_info.type:
                adjacency_fields.setErrorMessage("Input Adjacency Table Neighbor Region ID Field type must match Input Feature Region ID Field type.")
            else:
                adjacency_regions = set(adjacency_source_info.list) | set(adjacency_neighbor_info.list)
                feature_regions = set(feature_region_info.list)

                adjacency_regions_w_relationship = {
                    x
                    for a, b in zip(
                        adjacency_source_info.list, adjacency_neighbor_info.list
                    )
                    if a != b
                    for x in (a, b)
                }

                if bool(adjacency_regions - feature_regions):
                    adjacency_fields.setErrorMessage("Input Adjacency Table Fields must only contain values present in Input Feature Region ID Field.")
                elif bool(feature_regions - adjacency_regions_w_relationship):
                    adjacency_fields.setErrorMessage("Every Input Feature Region ID must have at least one non-self adjacent Region ID.")

        return

    def execute(self, parameters, messages):
        """The source code of the tool."""
        messages.AddMessage("Preparing data...")

        data_url = parameters[0]
        data_fields = parameters[1]
        feature_url = parameters[2]
        feature_fields = parameters[3]
        additional_opt = parameters[4]
        estimates_out = parameters[5]
        data_ageGrp_id = parameters[6]
        std_pop_yr = parameters[7]
        age_std_groups = parameters[8]
        adjacency_url = parameters[9]
        adjacency_fields = parameters[10]
        
        data_fields_name = arcpy_extras.get_valueTableValues(data_fields)[0]
        if data_ageGrp_id.valueAsText is not None:
            data_fields_name.append(data_ageGrp_id.valueAsText)
        data_region_name = data_fields_name[0]
        data_event_name = data_fields_name[1]
        data_pop_name = data_fields_name[2]
        feature_region_name = str(feature_fields.values[0][0])
        ci_pct, rates_per, n_years, iteration_lvl = additional_opt.values[0]
        match iteration_lvl:
            case "Low":
                n_iterations = 6_000
            case "Medium":
                n_iterations = 24_000
            case "High":
                n_iterations = 48_000

        # Get the age group distribution
        age_std_groups_arr = []
        age_std_groups_names = []
        if age_std_groups.values is not None:
            for lv, uv, in age_std_groups.values:
                lv_index = [i for i, grp in enumerate(census.constants.AGE_GROUPS) if grp.startswith(lv)][0]
                uv_index = [i for i, grp in enumerate(census.constants.AGE_GROUPS) if grp.endswith(uv)][0]
                age_std_groups_arr.append(census.constants.AGE_GROUPS[lv_index:(uv_index + 1)])
                age_std_groups_names.append( lv + ("to" + uv if uv != "85up" else "up") )

        # Read in data
        data = arcpy_extras.get_pandas(data_url.valueAsText, data_fields_name)
        age_groups = [""]
        num_group = 1

        data = data.sort_values(by = [data_region_name])
        regions = data[data_region_name].unique().tolist()
        num_region = data[data_region_name].nunique()
        if data_ageGrp_id.valueAsText is not None:
            age_order = {g: i for i, g in enumerate(census.constants.AGE_GROUPS)}

            data["_age_ord"] = data[data_ageGrp_id.valueAsText].map(age_order)
            data = data.sort_values([data_region_name, "_age_ord"]).drop(columns="_age_ord")

            age_groups = sorted(data[data_ageGrp_id.valueAsText].unique(), key=age_order.get)
        elif num_region != len(data.index):
            data = data.groupby(data_region_name).agg({data_event_name : 'sum', data_pop_name : "sum"})
            messages.addWarningMessage("Repeated Region IDs were detected. Population and Event Counts were aggregated to totals.")
        
        Y = np.array(data[data_event_name]).reshape([num_region, num_group])
        n = np.array(data[data_pop_name]).reshape([num_region, num_group])

        std_pop = 1
        # Klein, et al. 2000 standard population
        if (std_pop_yr.valueAsText == "2000"): 
            std_pop = np.array([18987, 39977, 38077, 37233, 44659, 37030, 23961, 18136, 12315, 4259])
        # 2010 standard population
        if (std_pop_yr.valueAsText == "2010"):
            std_pop = np.array([20203362, 41025851, 43626342, 41063948, 41070606, 45006716, 36482729, 21713429, 13061122, 5493433])
        if std_pop_yr.valueAsText is not None:
            std_pop = std_pop[np.isin(census.constants.AGE_GROUPS, age_groups)]

        # Create adjacency matrix
        index_of = {region: i for i, region in enumerate(regions)}
        adj_sets = [set() for _ in range(len(regions))]

        if adjacency_url.valueAsText is not None:
            adjacency_fields_name = arcpy_extras.get_valueTableValues(adjacency_fields)[0]
            adjacency_source_info = arcpy_extras.get_fieldInfo(
                adjacency_url.valueAsText, adjacency_fields_name[0]
            )
            adjacency_neighbor_info = arcpy_extras.get_fieldInfo(
                adjacency_url.valueAsText, adjacency_fields_name[1]
            )
            pairs = zip(adjacency_source_info.list, adjacency_neighbor_info.list)
        else:
            messages.addMessage("Creating adjacency matrix ...")
            temp_adj_table = r"memory\adjTable"

            try:
                arcpy.analysis.PolygonNeighbors(
                    in_features=feature_url.valueAsText,
                    out_table=temp_adj_table,
                    in_fields=feature_region_name,
                    area_overlap="NO_AREA_OVERLAP",
                    both_sides="BOTH_SIDES",
                )

                all_fields = arcpy.ListFields(temp_adj_table)
                pair_fields = [
                    f.name
                    for f in all_fields
                    if f.type != "OID"
                    and f.name.upper() not in ("AREA", "LENGTH", "NODE_COUNT")
                ]
                if len(pair_fields) != 2:
                    raise RuntimeError(
                        f"Expected 2 neighbor ID fields, found: {[f.name for f in all_fields]}"
                    )

                with arcpy.da.SearchCursor(temp_adj_table, pair_fields) as cursor:
                    pairs = list(cursor)
            finally:
                if arcpy.Exists(temp_adj_table):
                    arcpy.management.Delete(temp_adj_table)

        for source, neighbor in pairs:
            if source == neighbor:
                continue
            u, v = index_of[source], index_of[neighbor]
            adj_sets[u].add(v)
            adj_sets[v].add(u)

        adj = [sorted(neighbors) for neighbors in adj_sets]

        # Error if any region has no adjacent regions
        no_adjregions = [i for i, adj_regions in enumerate(adj) if len(adj_regions) == 0]
        if no_adjregions:
            err = "Each Input Feature Region must have at least one adjacent region. See "
            err += (
                arcpy_extras.row_string(no_adjregions)
                + ". If using Census geographies, try using TIGER/Line Boundaries."
            )
            messages.addErrorMessage(err)
            return

        # Generate estimates
        messages.AddMessage("Generating estimates...")
        theta_out = model.runner.gibbs_rucar(Y, n, adj, std_pop, n_iterations)
        output = model.param_updates.expit(theta_out) * rates_per / n_years

        # If age standardized, generate age_groups
        if age_std_groups.values is not None:
            for ages in age_std_groups_arr:
                output = model.runner.age_std(output, age_groups, std_pop, ages)
            age_groups.extend(age_std_groups_names)
        
        medians, ci_lo, ci_hi, ci_chart = model.runner.get_medians(output, regions, age_groups, ci_pct)

        # If age standardized, combine output with prefixes, else just rename the output cols
        output = output_cols = []
        ci_lvl = int(100 * ci_pct)
        if age_std_groups.values is not None:
            medians = medians.add_prefix("median_")
            ci_lo = ci_lo.add_prefix(f"CI{ci_lvl}lower_")
            ci_hi = ci_hi.add_prefix(f"CI{ci_lvl}upper_")
            ci_chart = ci_chart.add_prefix("relLvl_")
            output = pd.concat([medians, ci_lo, ci_hi, ci_chart], axis = 1)
            for i, med in enumerate(medians.columns):
                output_cols.extend([ medians.columns[i], ci_lo.columns[i], ci_hi.columns[i], ci_chart.columns[i] ])
            output = output[output_cols].reset_index()
        else:
            output = pd.concat([medians, ci_lo, ci_hi, ci_chart], axis = 1).reset_index()
            output_cols = ["median", f"CI{ci_lvl}lower", f"CI{ci_lvl}upper", "relLvl"]
        output.columns = [data_region_name] + output_cols

        arcpy_extras.pandas_to_table(output, estimates_out.valueAsText)
    
        messages.AddMessage("Model finished!")

        return

    def postExecute(self, parameters):
        """This method takes place after outputs are processed and
        added to the display."""
        return

class IDP:
    def __init__(self):
        """Define the tool (tool name is the name of the class)."""
        self.label = "Individual Data Processor"
        self.description = ""

    def getParameterInfo(self):
        """Define the tool parameters."""

        param_byAge = arcpy.Parameter(
            displayName="Age Stratified",
            name="ByAge",
            datatype="GPBoolean",
            parameterType="Required",
            direction="Input"
        )
        param_byAge.value = True

        param_idv_data = arcpy.Parameter(
            displayName="Input Individual Data",
            name="InputIndividualData",
            datatype="GPTableView",
            parameterType="Required",
            direction="Input"
        )

        param_idvWAge_data_fields = arcpy.Parameter(
            displayName="Input Individual Data Fields",
            name="InputIndividualDataFieldsWAge",
            datatype="GPValueTable",
            parameterType="Optional",
            direction="Input"
        )
        param_idvWAge_data_fields.parameterDependencies = [param_idv_data.name]
        param_idvWAge_data_fields.columns = [['Field', 'Region ID'], ['Field', 'Age']]
        param_idvWAge_data_fields.controlCLSID = '{1A1CA7EC-A47A-4187-A15C-6EDBA4FE0CF7}'
        
        param_idvWOAge_data_fields = arcpy.Parameter(
            displayName="Input Individual Data Fields",
            name="InputIndividualDataFieldsWOAge",
            datatype="GPValueTable",
            parameterType="Optional",
            direction="Input"
        )
        param_idvWOAge_data_fields.parameterDependencies = [param_idv_data.name]
        param_idvWOAge_data_fields.columns = [['Field', 'Region ID']]
        param_idvWOAge_data_fields.controlCLSID = '{1A1CA7EC-A47A-4187-A15C-6EDBA4FE0CF7}'
        param_idvWOAge_data_fields.enabled = False

        param_pop_data = arcpy.Parameter(
            displayName="Input Population Data",
            name="InputPopulationData",
            datatype="GPTableView",
            parameterType="Required",
            direction="Input"
        )

        param_popWAge_data_fields = arcpy.Parameter(
            displayName="Input Population Data Fields",
            name="InputPopulationDataFieldsWAge",
            datatype="GPValueTable",
            parameterType="Optional",
            direction="Input"
        )
        param_popWAge_data_fields.parameterDependencies = [param_pop_data.name]
        param_popWAge_data_fields.columns = [['Field', 'Region ID'], ['Field', 'Population Count'], ['Field', 'Age Group']]
        param_popWAge_data_fields.controlCLSID = '{1A1CA7EC-A47A-4187-A15C-6EDBA4FE0CF7}'
        
        param_popWOAge_data_fields = arcpy.Parameter(
            displayName="Input Population Data Fields",
            name="InputPopulationDataFieldsWOAge",
            datatype="GPValueTable",
            parameterType="Optional",
            direction="Input"
        )
        param_popWOAge_data_fields.parameterDependencies = [param_pop_data.name]
        param_popWOAge_data_fields.columns = [['Field', 'Region ID'], ['Field', 'Population Count']]
        param_popWOAge_data_fields.controlCLSID = '{1A1CA7EC-A47A-4187-A15C-6EDBA4FE0CF7}'
        param_popWOAge_data_fields.enabled = False

        param_ftr = arcpy.Parameter(
            displayName="Input Feature",
            name="InputFeature",
            datatype="GPFeatureLayer",
            parameterType="Required",
            direction="Input"
        )
        
        param_ftr_fields = arcpy.Parameter(
            displayName="Input Feature Fields",
            name="InputFeatureFields",
            datatype="GPValueTable",
            parameterType="Required",
            direction="Input"
        )
        param_ftr_fields.parameterDependencies = [param_ftr.name]
        param_ftr_fields.columns = [['Field', 'Region ID']]
        param_ftr_fields.controlCLSID = '{1A1CA7EC-A47A-4187-A15C-6EDBA4FE0CF7}'

        param_out_table = arcpy.Parameter(
            displayName="Output Table",
            name="OutputTable",
            datatype="GPTableView",
            parameterType="Required",
            direction="Output"
        )

        params = [
            param_byAge,
            param_idv_data,
            param_idvWAge_data_fields,
            param_idvWOAge_data_fields,
            param_pop_data,
            param_popWAge_data_fields,
            param_popWOAge_data_fields,
            param_ftr,
            param_ftr_fields,
            param_out_table
        ]

        return params

    def isLicensed(self):
        """Set whether the tool is licensed to execute."""

        return True

    def updateParameters(self, parameters):
        """Modify the values and properties of parameters before internal
        validation is performed.  This method is called whenever a parameter
        has been changed."""
        
        byAge = parameters[0]
        idv_data_url = parameters[1]
        idvWAge_data_fields = parameters[2]
        idvWOAge_data_fields = parameters[3]
        pop_data_url = parameters[4]
        popWAge_data_fields = parameters[5]
        popWOAge_data_fields = parameters[6]
        ftr_url = parameters[7]
        ftr_fields = parameters[8]
        out_table = parameters[9]

        idvWAge_data_fields.enabled = byAge.value
        idvWOAge_data_fields.enabled = not byAge.value
        popWAge_data_fields.enabled = byAge.value
        popWOAge_data_fields.enabled = not byAge.value

        idvWAge_fields_name = arcpy_extras.get_valueTableValues(idvWAge_data_fields)[0]
        idvWOAge_fields_name = arcpy_extras.get_valueTableValues(idvWOAge_data_fields)[0]
        popWAge_fields_name = arcpy_extras.get_valueTableValues(popWAge_data_fields)[0]
        popWOAge_fields_name = arcpy_extras.get_valueTableValues(popWOAge_data_fields)[0]

        if byAge.value:
            idvWOAge_data_fields.values = [[idvWAge_fields_name[0]]]
            popWOAge_data_fields.values = [popWAge_fields_name[0:2]]
        else:
            idvWAge_data_fields.values = [[idvWOAge_fields_name[0], idvWAge_fields_name[1]]]
            popWAge_data_fields.values = [popWOAge_fields_name[0:2] + [popWAge_fields_name[2]]]
        
        return

    def updateMessages(self, parameters):
        """Modify the messages created by internal validation for each tool
        parameter. This method is called after internal validation."""
        
        byAge = parameters[0]
        idv_data_url = parameters[1]
        idvWAge_data_fields = parameters[2]
        idvWOAge_data_fields = parameters[3]
        pop_data_url = parameters[4]
        popWAge_data_fields = parameters[5]
        popWOAge_data_fields = parameters[6]
        ftr_url = parameters[7]
        ftr_fields = parameters[8]
        out_table = parameters[9]

        # Get enabled fields
        if byAge.value:
            idv_data_fields = idvWAge_data_fields
            pop_data_fields = popWAge_data_fields
        else:
            idv_data_fields = idvWOAge_data_fields
            pop_data_fields = popWOAge_data_fields

        idv_fields_name = arcpy_extras.get_valueTableValues(idv_data_fields)[0]
        idv_region_info = arcpy_extras.get_fieldInfo(idv_data_url.valueAsText, idv_fields_name[0])
        idv_age_info = arcpy_extras.get_fieldInfo(idv_data_url.valueAsText, idv_fields_name[1] if byAge.value else None)
        pop_fields_name = arcpy_extras.get_valueTableValues(pop_data_fields)[0]
        pop_region_info = arcpy_extras.get_fieldInfo(pop_data_url.valueAsText, pop_fields_name[0])
        pop_pop_info = arcpy_extras.get_fieldInfo(pop_data_url.valueAsText, pop_fields_name[1])
        pop_ageGrp_info = arcpy_extras.get_fieldInfo(pop_data_url.valueAsText, pop_fields_name[2] if byAge.value else None)
        ftr_fields_name = arcpy_extras.get_valueTableValues(ftr_fields)[0]
        ftr_region_info = arcpy_extras.get_fieldInfo(ftr_url.valueAsText, ftr_fields_name[0])
        
        # Make field parameters required based on off byAge
        if byAge.value:
            arcpy_extras.set_valueTableRequired(idvWAge_data_fields)
            arcpy_extras.set_valueTableRequired(popWAge_data_fields)
        else:
            arcpy_extras.set_valueTableRequired(idvWOAge_data_fields)
            arcpy_extras.set_valueTableRequired(popWOAge_data_fields)

        # Check for Nulls
        if idv_region_info.exists and None in idv_region_info.list:
            err = "Input Individual Data Region ID Field must not contain Null values. See "
            err += arcpy_extras.row_string([i for i, elem in enumerate(idv_region_info.list) if elem is None]) + "."
            idv_data_fields.setErrorMessage(err)
        if byAge.value and idv_age_info.exists and None in idv_age_info.list:
            err = "Input Individual Data Age Field must not contain Null values. See "
            err += arcpy_extras.row_string([i for i, elem in enumerate(idv_age_info.list) if elem is None]) + "."
            idv_data_fields.setErrorMessage(err)
        if pop_region_info.exists and None in pop_region_info.list:
            err = "Input Population Data Region ID Field must not contain Null values. See "
            err += arcpy_extras.row_string([i for i, elem in enumerate(pop_region_info.list) if elem is None]) + "."
            pop_data_fields.setErrorMessage(err)
        if pop_pop_info.exists and None in pop_pop_info.list:
            err = "Input Population Data Population Count Field must not contain Null values. See  "
            err += arcpy_extras.row_string([i for i, elem in enumerate(pop_pop_info.list) if elem is None]) + "."
            pop_data_fields.setErrorMessage(err)
        if byAge.value and pop_ageGrp_info.exists and None in pop_ageGrp_info.list:
            err = "Input Population Data Age Field must not contain Null values. See "
            err += arcpy_extras.row_string([i for i, elem in enumerate(pop_ageGrp_info.list) if elem is None]) + "."
            pop_data_fields.setErrorMessage(err)
        if ftr_region_info.exists and None in ftr_region_info.list:
            err = "Input Feature Region ID Field must not contain Null values. See "
            err += arcpy_extras.row_string([i for i, elem in enumerate(ftr_region_info.list) if elem is None]) + "."
            ftr_fields.setErrorMessage(err)
        
        # Check for data types
        if idv_region_info.exists and idv_region_info.type not in ["SmallInteger", "Integer", "BigInteger", "String"]:
            idv_data_fields.setErrorMessage("Input Individual Data Region ID Field must be of type Integer or String.")
        if byAge.value and idv_age_info.exists and idv_age_info.type not in ["SmallInteger", "Integer", "BigInteger", "Double"]:
            idv_data_fields.setErrorMessage("Input Individual Data Age Field must be of type Integer or Double.")
        if pop_region_info.exists and pop_region_info.type not in ["SmallInteger", "Integer", "BigInteger", "String"]:
            pop_data_fields.setErrorMessage("Input Population Data Region ID Field must be of type Integer or String.")
        if pop_pop_info.exists and pop_pop_info.type not in ["SmallInteger", "Integer", "BigInteger"]:
            pop_data_fields.setErrorMessage("Input Population Data Population Count Field must be of type Integer.")
        if byAge.value and pop_ageGrp_info.exists and pop_ageGrp_info.type not in ["String"]:
            pop_data_fields.setErrorMessage("Input Population Data Age Group Field must be of type String.")
        if ftr_region_info.exists and ftr_region_info.type not in ["SmallInteger", "Integer", "BigInteger", "String"]:
            idv_data_fields.setErrorMessage("Input Feature Region ID Field must be of type Integer or String.")
        
        # Check if Individual Age is negative
        if byAge.value and idv_age_info.exists and not idv_data_fields.hasError() and any(age < 0 for age in idv_age_info.list):
            err = "Input Individual Data Age Field contains a negative value at "
            err += arcpy_extras.row_string([i for i, elem in enumerate(idv_age_info.list) if elem < 0]) + "."
            pop_data_fields.setErrorMessage(err)

        # Check if Output Table exists
        if arcpy_extras.exists(out_table.valueAsText):
            out_table.setErrorMessage("Output Table must not already exist.")

        # Check if repeated data regions
        if not byAge.value and pop_region_info.exists and len(pop_region_info.list) != len(set(pop_region_info.list)):
            pop_data_fields.setWarningMessage("Repeated Input Population Data Region IDs are detected. Population Counts will be aggregated to totals if no age standardization is applied.")

        # Check Individual and Population data relationships
        if (idv_region_info.exists and pop_region_info.exists and 
            not idv_data_fields.hasError() and not pop_data_fields.hasError()):
            # Check if Region ID types are the same
            if idv_region_info.type != pop_region_info.type:
                pop_data_fields.setErrorMessage("Input Population Data Region ID Field type must match Input Individual Data Region ID Field type.")
            else:
                # Check if Individual Data contains Region IDs not present in Population Data
                idv_only_regions = set(idv_region_info.list) - set(pop_region_info.list)
                if len(idv_only_regions) != 0:
                    err = "Input Individual Data Region ID Field must not contain a value not present in Input Population Data Region ID Field. See "
                    err += arcpy_extras.row_string([i for i, elem in enumerate(idv_region_info.list) if elem not in pop_region_info.list]) + "."
                    pop_data_fields.setErrorMessage(err)

        # Check Population Data and Feature relationships
        if (pop_region_info.exists and ftr_region_info.exists and
            not pop_data_fields.hasError() and not ftr_fields.hasError()):
            # Check if Region ID types are the same
            if pop_region_info.type != ftr_region_info.type:
                ftr_fields.setErrorMessage("Input Population Data Region ID Field must match Input Feature Region ID Field type.")
            else:
                # Check if Population Data contains Region IDs not present in Feature
                pop_only_regions = set(pop_region_info.list) - set(ftr_region_info.list)
                if len(pop_only_regions) != 0:
                    err = "Input Population Data Region ID Field must only contain values present in Input Feature Region ID Field. See "
                    err += arcpy_extras.row_string([i for i, elem in enumerate(pop_region_info.list) if elem not in ftr_region_info.list]) + "."
                    pop_data_fields.setErrorMessage(err)
                # Check if Feature contains Region IDs not present in Population Data
                ftr_only_regions = set(ftr_region_info.list) - set(pop_region_info.list)
                if len(ftr_only_regions) != 0:
                    err = "Input Feature Region ID Field contains a value not present in Input Population Data Region ID Field at "
                    err += arcpy_extras.row_string([i for i, elem in enumerate(ftr_region_info.list) if elem not in pop_region_info.list]) + "."
                    err += "\n\nPopulation within these regions will be assumed to be 0."
                    ftr_fields.setWarningMessage(err)

        # Check Individual Data and Feature relationships
        if (idv_region_info.exists and ftr_region_info.exists and 
            not idv_data_fields.hasError() and not ftr_fields.hasError()):
            if idv_region_info.type == ftr_region_info.type:
                # Check if Individual Data contains Region IDs not present in Population Data
                idv_only_regions = set(idv_region_info.list) - set(ftr_region_info.list)
                if len(idv_only_regions) != 0:
                    err = "Input Individual Data Region ID Field must only contain values present in Feature Region ID Field. See "
                    err += arcpy_extras.row_string([i for i, elem in enumerate(idv_region_info.list) if elem not in ftr_region_info.list]) + "."
                    idv_data_fields.setErrorMessage(err)
                    
        if pop_ageGrp_info.exists and not pop_data_fields.hasError():
            ageGrp_unique = list(set(pop_ageGrp_info.list))
            ageGrp_invalid = [group for group in ageGrp_unique if group not in census.constants.AGE_GROUPS]
            # Check if there are any invalid age groups
            if len(ageGrp_invalid) != 0:
                err = "Age Group Field must only contain valid age groups. See "
                err += arcpy_extras.row_string([i for i, elem in enumerate(pop_ageGrp_info.list) if elem not in census.constants.AGE_GROUPS]) + "."
                pop_data_fields.setErrorMessage(err)
            elif pop_region_info.exists:
                ageGrp_dict = {}
                for i, region in enumerate(pop_region_info.list):
                    ageGrp_dict.setdefault(region, []).append(pop_ageGrp_info.list[i])
                regions_ageGrp_nunique = [len(set(ageGrp_dict[region])) for region in ageGrp_dict]
                regions_ageGrp_n = [len(ageGrp_dict[region]) for region in ageGrp_dict]
                # Check if there duplicate age groups
                if regions_ageGrp_nunique != regions_ageGrp_n:
                    pop_data_fields.setErrorMessage("All Regions must not have any duplicate Age Groups.")
                # Check if there missing age groups
                elif len(set(regions_ageGrp_n)) != 1:
                    pop_data_fields.setErrorMessage("All Regions must have the same Age Groups.")

        return

    def execute(self, parameters, messages):
        """The source code of the tool."""

        byAge = parameters[0]
        idv_data_url = parameters[1]
        idvWAge_data_fields = parameters[2]
        idvWOAge_data_fields = parameters[3]
        pop_data_url = parameters[4]
        popWAge_data_fields = parameters[5]
        popWOAge_data_fields = parameters[6]
        ftr_url = parameters[7]
        ftr_fields = parameters[8]
        out_table = parameters[9]

        # Get enabled fields
        idv_data_fields = pop_data_fields = None
        if byAge.value:
            idv_data_fields = idvWAge_data_fields
            pop_data_fields = popWAge_data_fields
        else:
            idv_data_fields = idvWOAge_data_fields
            pop_data_fields = popWOAge_data_fields
        
        idv_fields_name = arcpy_extras.get_valueTableValues(idv_data_fields)[0]
        idv_region_name = idv_fields_name[0]
        idv_age_name = idv_fields_name[1] if byAge.value else None
        pop_fields_name = arcpy_extras.get_valueTableValues(pop_data_fields)[0]
        pop_region_name = pop_fields_name[0]
        pop_pop_name = pop_fields_name[1]
        pop_ageGrp_name = pop_fields_name[2] if byAge.value else None
        ftr_fields_name = arcpy_extras.get_valueTableValues(ftr_fields)[0]
        ftr_region_name = ftr_fields_name[0]

        idv_data = arcpy_extras.get_pandas(idv_data_url.valueAsText, idv_fields_name)
        pop_data = arcpy_extras.get_pandas(pop_data_url.valueAsText, pop_fields_name)
        ftr_data = arcpy_extras.get_pandas(ftr_url.valueAsText, ftr_fields_name)

        idv_data = idv_data.rename(columns = {idv_region_name: "GEOID"})
        pop_data = pop_data.rename(columns = {pop_region_name: "GEOID", pop_pop_name: "PopulationCount"})
        ftr_data = ftr_data.rename(columns = {ftr_region_name: "GEOID"})

        if byAge.value:
            def classify_age(age):
                if age <= 4: return "0-4"
                elif age <= 14: return "5-14"
                elif age <= 24: return "15-24"
                elif age <= 34: return "25-34"
                elif age <= 44: return "35-44"
                elif age <= 54: return "45-54"
                elif age <= 64: return "55-64"
                elif age <= 74: return "65-74"
                elif age <= 84: return "75-84"
                else: return "85up"

            pop_data = pop_data.rename(columns = {pop_ageGrp_name: "AgeGroup"})
            idv_data = (
                idv_data
                .assign(AgeGroup = lambda x: x[idv_age_name].apply(classify_age))                
                .drop(idv_age_name, axis = 1)
            )
            data_groups = ["GEOID", "AgeGroup"]
        else:
            data_groups = ["GEOID"]

            if pop_data["GEOID"].nunique() != len(pop_data.index):  
                pop_data = pop_data.groupby("GEOID").agg({"PopulationCount" : 'sum'}).reset_index()
                messages.addWarningMessage("Repeated Input Population Data Region IDs were detected. Population Counts were aggregated to totals.")

        # If there are regions in Feature not in Population Data, set population to 0 and warn
        if set(pop_data["GEOID"].unique()) != set(ftr_data["GEOID"].unique()):
            index_names = ["GEOID"]
            if byAge.value:
                index_names.append("AgeGroup")
                index_vals = [ftr_data["GEOID"].unique(), pop_data["AgeGroup"].unique()]
                index = pd.MultiIndex.from_product(index_vals, names = index_names)
            else:
                index = ftr_data["GEOID"].unique().tolist()
            pop_data = pop_data.set_index(index_names).reindex(index, fill_value=0).reset_index()
            messages.addWarningMessage("Input Feature Region ID Field contains at least one value not present in Input Population Data Region ID Field. Population within these regions were assumed to be 0.")
        
        event_counts = idv_data.groupby(data_groups).size().reset_index(name="EventCount")
        event_data = (
            pop_data
            .merge(event_counts, on=data_groups, how="left")
            .fillna({"EventCount": 0})
            .assign(EventCount=lambda df: df["EventCount"].astype(int))
            .filter(items = data_groups + ["PopulationCount", "EventCount"])
        )

        # Warn if Event Count >= Population Count
        equal100_rate_rows = np.where(event_data["EventCount"] == event_data["PopulationCount"])[0].tolist()
        if equal100_rate_rows:
            warn = "Event Count is equal to Population Count at "
            warn += arcpy_extras.row_string(equal100_rate_rows) + "."
            messages.addWarningMessage(warn)
        above100_rate_rows = np.where(event_data["EventCount"] > event_data["PopulationCount"])[0].tolist()
        if above100_rate_rows:
            warn = "Event Count is greater than to Population Count at "
            warn += arcpy_extras.row_string(above100_rate_rows) + "."
            warn += "\n\nThe Rate Stabilizing Tool cannot produce reliable rates where the Event Count exceeds the Population Count."
            messages.addWarningMessage(warn)

        arcpy_extras.pandas_to_table(event_data, out_table.valueAsText)

        return

    def postExecute(self, parameters):
        """This method takes place after outputs are processed and
        added to the display."""

        return
    
class CDR:
    def __init__(self):
        """Define the tool (tool name is the name of the class)."""
        self.label = "Census Data Retriever"
        self.description = ""

        toolbox_dir = os.path.dirname(os.path.abspath(__file__))
        self.api_key_file_path = os.path.join(toolbox_dir, "census_api_key.txt")

    def get_stored_api_key(self):
        """Reads the key from the plain text file if it exists."""
        if os.path.exists(self.api_key_file_path):
            with open(self.api_key_file_path, 'r') as f:
                return f.read().strip()
        return None

    def save_api_key(self, api_key):
        """Writes the key to the plain text file."""
        with open(self.api_key_file_path, 'w') as f:
            f.write(api_key.strip())

    def is_valid_api_key(self, key):
        """Test a Census API key against a lightweight endpoint and cache the result."""
        if not key:
            return False

        key = key.strip()

        if not _CENSUS_KEY_PATTERN.match(key):
            return False

        if key in _KEY_CACHE:
            return _KEY_CACHE[key]

        url = "https://api.census.gov/data/2020/dec/pl"
        params = {"get": "NAME", "for": "state:01", "key": key}

        try:
            resp = requests.get(url, params=params, timeout=5)
            is_valid = resp.status_code == 200 and isinstance(resp.json(), list)
        except (requests.RequestException, ValueError):
            is_valid = False

        _KEY_CACHE[key] = is_valid
        return is_valid

    def getParameterInfo(self):
        """Define the tool parameters."""

        param_byAge = arcpy.Parameter(
            displayName="Age Stratified",
            name="ByAge",
            datatype="GPBoolean",
            parameterType="Required",
            direction="Input"
        )
        param_byAge.value = True

        param_data_fields = arcpy.Parameter(
            displayName = "Request Parameters",
            name = "InputTableFields",
            datatype = "GPValueTable",
            parameterType = "Required",
            direction = "Input"
        )
        param_data_fields.columns = [['String', 'Survey'], ['String', 'Year'], ['String', 'Geography'], ['String', 'State']]
        param_data_fields.filters[0].type = "ValueList"
        param_data_fields.filters[0].list = ["5-year ACS", "Decennial"]
        param_data_fields.filters[1].type = "ValueList"
        param_data_fields.filters[1].list = census.constants.ACS_YEARS
        param_data_fields.filters[2].type = "ValueList"
        param_data_fields.filters[2].list = ["County", "Tract"]
        param_data_fields.filters[3].type = "ValueList"
        param_data_fields.filters[3].list = list(census.constants.STATE_TO_FIPS.keys())
        param_data_fields.controlCLSID = '{1A1CA7EC-A47A-4187-A15C-6EDBA4FE0CF7}'

        param_out_table = arcpy.Parameter(
            displayName="Output Table",
            name="OutputTable",
            datatype="DETable",
            parameterType="Required",
            direction="Output"
        )

        param_geom_type = arcpy.Parameter(
            displayName="Geometry Type",
            name="GeometryType",
            datatype="GPString",
            parameterType="Optional",
            direction="Input",
            category="Geography (optional)"
        )
        param_geom_type.filter.type = "ValueList"
        param_geom_type.filter.list = ["TIGER", "Cartographic"]
        
        param_api_key = arcpy.Parameter(
            displayName = "API Key",
            name = "APIKey",
            datatype = "GPString",
            parameterType = "Optional",
            direction = "Input"
        )

        param_out_feature = arcpy.Parameter(
            displayName="Output Feature",
            name="OutputFeature",
            datatype="DEFeatureClass",
            parameterType="Optional",
            direction="Output",
            category="Geography (optional)"
        )

        params = [
            param_byAge,
            param_data_fields,
            param_out_table,
            param_geom_type,
            param_api_key,
            param_out_feature
        ]
        return params

    def isLicensed(self):
        """Set whether the tool is licensed to execute."""
        return True

    def updateParameters(self, parameters):
        """Modify the values and properties of parameters before internal
        validation is performed.  This method is called whenever a parameter
        has been changed."""
        byAge = parameters[0]
        req_param = parameters[1]
        out_table = parameters[2]
        geom_type = parameters[3]
        api_key = parameters[4]
        out_feature = parameters[5]

        req_param_val = arcpy_extras.get_valueTableValues(req_param)[0]
        req_survey = req_param_val[0]
        req_year = req_param_val[1]
        req_geography = req_param_val[2]
        req_state = req_param_val[3]
        req_geom_type = geom_type.valueAsText
        req_out_feature = out_feature.valueAsText

        if not req_survey:
            pass
        elif req_survey == "5-year ACS":
            req_param.filters[1].list = census.constants.ACS_YEARS
        elif req_survey == "Decennial":
            req_param.filters[1].list = census.constants.DEC_YEARS

        # No geometry for 2009
        if req_year == "2005-2009":
            geom_type.enabled = False
            geom_type.value = None
            out_feature.enabled = False
            out_feature.value = None
        else:
            geom_type.enabled = True
            out_feature.enabled = True

        if req_year in census.constants.ACS_YEARS and req_year in ["2007-2011", "2008-2012"]:
            geom_type.filter.list = ["TIGER"]
        else:
            geom_type.filter.list = ["TIGER", "Cartographic"]

        stored_key = self.get_stored_api_key()
        if stored_key and self.is_valid_api_key(stored_key):
            api_key.enabled = False
            api_key.value = None
        else:
            api_key.enabled = True
            if stored_key and not api_key.altered:
                api_key.value = stored_key
        
        return

    def updateMessages(self, parameters):
        """Modify the messages created by internal validation for each tool
        parameter. This method is called after internal validation."""
        byAge = parameters[0]
        req_param = parameters[1]
        out_table = parameters[2]
        geom_type = parameters[3]
        api_key = parameters[4]
        out_feature = parameters[5]

        req_param_val = arcpy_extras.get_valueTableValues(req_param)[0]
        req_survey = req_param_val[0]
        req_year = req_param_val[1]
        req_geography = req_param_val[2]
        req_state = req_param_val[3]
        req_geom_type = geom_type.valueAsText
        req_out_feature = out_feature.valueAsText

        if req_geom_type:
            arcpy_extras.set_parameterRequired(out_feature)
        if req_out_feature:
            arcpy_extras.set_parameterRequired(geom_type)
        
        stored_key = self.get_stored_api_key()
        if not (stored_key and self.is_valid_api_key(stored_key)):
            arcpy_extras.set_parameterRequired(api_key)
            entered_key = api_key.valueAsText

            if entered_key and not self.is_valid_api_key(entered_key):
                if entered_key == stored_key:
                    api_key.setErrorMessage(
                        "Your stored API key is invalid or has not been activated yet. "
                        "Please activate it or enter a working API key."
                    )
                else:
                    api_key.setErrorMessage(
                        "The entered API key is invalid or has not been activated yet."
                    )

        return

    def execute(self, parameters, messages):
        """The source code of the tool."""
        byAge = parameters[0]
        req_param = parameters[1]
        out_table = parameters[2]
        geom_type = parameters[3]
        api_key = parameters[4]
        out_feature = parameters[5]

        req_param_val = arcpy_extras.get_valueTableValues(req_param)[0]
        req_survey = req_param_val[0]
        req_year = req_param_val[1]
        req_geography = req_param_val[2]
        req_state = req_param_val[3]
        req_geom_type = geom_type.valueAsText
        req_api_key = api_key.valueAsText
        req_out_feature = out_feature.valueAsText

        if req_api_key:
            self.save_api_key(req_api_key) 
        else:
            req_api_key = self.get_stored_api_key()
        
        resp_df = census.data.get_census(
            req_survey, 
            req_year, 
            req_geography, 
            req_state, 
            byAge.value,
            req_api_key
        )
        arcpy_extras.pandas_to_table(resp_df, out_table.valueAsText)

        census.geometry.get_geometry(
            req_geography,
            req_geom_type, 
            req_year, 
            req_state, 
            req_out_feature
        )

        return

    def postExecute(self, parameters):
        """This method takes place after outputs are processed and
        added to the display."""
        return

