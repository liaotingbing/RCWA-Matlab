classdef Geometry3D < handle
    properties (Access = public)
        num_Structure = 0
        Structure
        material_background
    end

    methods (Access = public)
        %% Construct Function
        function obj = Geometry3D(material_background)
            %   Scalar[er ; mur]
            %   Diagnal[erx ery erz ; mrx mry mrz]
            %   Tensor[ erxx erxy erxz ;
            %         eryx eryy eryx ;
            %         erzx erzy erzz ;
            %          mrxx mrxy mrxz ;
            %         mryx mryy mryx ;
            %         mrzx mrzy mrzz ;
            % ]

            obj.material_background = (material_background);
        end
        %% Add Rectangle
        function obj = add_Rectangle(obj, center, span, material, order)
            obj.num_Structure = obj.num_Structure + 1;
            obj.Structure{obj.num_Structure}.type = "Rectangle";
            obj.Structure{obj.num_Structure}.center = center;
            obj.Structure{obj.num_Structure}.span = span;
            obj.Structure{obj.num_Structure}.material = material;
            obj.Structure{obj.num_Structure}.order = order;

        end
        %% Add Sphere
        function obj = add_Sphere(obj , center , radius , material , order)
            obj.num_Structure = obj.num_Structure + 1;
            obj.Structure{obj.num_Structure}.type = "Sphere";
            obj.Structure{obj.num_Structure}.center = center;
            obj.Structure{obj.num_Structure}.radius = radius;
            obj.Structure{obj.num_Structure}.material = material;
            obj.Structure{obj.num_Structure}.order = order;
        end

        %% Add Cylinder

        function obj = add_Cylinder(obj , center , radius ,height , material , order)
            obj.num_Structure = obj.num_Structure + 1;
            obj.Structure{obj.num_Structure}.type = "Cylinder";
            obj.Structure{obj.num_Structure}.center = center;
            obj.Structure{obj.num_Structure}.radius = radius;
            obj.Structure{obj.num_Structure}.material = material;
            obj.Structure{obj.num_Structure}.height = height;
            obj.Structure{obj.num_Structure}.order = order;

        end

        %% Get Material of all Points

        function material = get_material(obj , x , y ,z)
            nxx = numel(x);
            nyy = numel(y);
            nzz = numel(z);

            % material = zeros( [nxx*nyy*nzz, size(obj.material_background  ) ]);
            % for ii = 1:nxx * nyy * nzz
            %     % ii = xx + (yy-1)*nx + (zz-1)*nx*ny
            %     zz = ceil(ii/nxx/nyy);
            %     yy = ceil((ii - (zz - 1) * nxx * nyy)/nxx);
            %     xx = ii - (yy - 1) * nxx - (zz - 1) * nxx * nyy;
            %     point = [x(xx), y(yy), z(zz)];
            %     material_point = get_point_material(obj , point) ;
            %     material(ii,: ) = material_point;
            % end
            % material = reshape(material , nxx , nyy , nzz ,  []);

            material = zeros([nxx, nyy, nzz, size(obj.material_background)]);
            for xx = 1:nxx
                for yy = 1:nyy
                    for zz = 1:nzz
                        point = [x(xx), y(yy), z(zz)];
                        material_point = get_point_material(obj , point);
                        material(xx, yy, zz, :) = material_point;
                    end
                end
            end

        end

        %% Show Material
        % function show_mesh(obj)
        %     pcolor(obj.eps.')
        %     axis equal
        %     xlabel("X um")
        %     ylabel("Y um")
        %     colorbar
        %     fontsize(20, "points")
        % end

        %%  Get Material of Point
        function material = get_point_material(obj , point)
            order = -1;
            material = obj.material_background;
            tmp = [];
            for kk = 1:obj.num_Structure
                switch obj.Structure{kk}.type
                    case "Rectangle"
                        if Geometry3D.isin_Rectangle(obj, point, obj.Structure{kk}.center, obj.Structure{kk}.span)
                            tmp = obj.Structure{kk}.material;
                        end
                    case "Cylinder"
                        if Geometry3D.isin_Cylinder(obj, point, obj.Structure{kk}.center, obj.Structure{kk}.radius, obj.Structure{kk}.height)
                            tmp = obj.Structure{kk}.material;
                        end
                    case "Sphere"
                        if Geometry3D.isin_Sphere(obj, point, obj.Structure{kk}.center, obj.Structure{kk}.radius)
                            tmp = obj.Structure{kk}.material;
                        end
                end
                if ~isempty(tmp) && obj.Structure{kk}.order >= order
                    order = obj.Structure{kk}.order;
                    material = tmp;
                end
            end
        end

    end


    methods (Static)
        %% Rectangle Level Set
        function isin = isin_Rectangle(~, point, center, span)
            level = max(abs(point-center)-span/2);
            if level > 0
                isin = false;
            else
                isin = true;
            end
        end

        %% Cylinder Lever Set
        function isin = isin_Cylinder(~, point, center, radius, height)
            level = max(norm(point(1:2)-center(1:2))-radius, abs(point(3)-center(3))-height/2);
            if level > 0
                isin = false;
            else
                isin = true;
            end
        end
        %% Sphere Level set
        function isin = isin_Sphere(~, point, center, radius)
            level = norm(point-center) - radius;
            if level > 0
                isin = false;
            else
                isin = true;
            end
        end


    end


end
