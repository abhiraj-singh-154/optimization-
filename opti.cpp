#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <set>
#include <numeric>
#include <random>

using namespace std;

struct building
{
    double x, y, cost;
    int id;
};

struct point
{
    double x, y;
    point(double x = 0, double y = 0) : x(x), y(y) {}
};

struct Centroid
{
    double x, y;
};

class polygonoptimizer
{
    vector<building> Building;
    int n, mink;
    double bestval;
    vector<point> bestpolygon;

    vector<point> createrectangle(const vector<int> &indices)
    {
        if (indices.empty())
        {
            return {};
        }

        double minX = Building[indices[0]].x;
        double maxX = Building[indices[0]].x;
        double minY = Building[indices[0]].y;
        double maxY = Building[indices[0]].y;

        for (int idx : indices)
        {
            minX = min(minX, Building[idx].x);
            maxX = max(maxX, Building[idx].x);
            minY = min(minY, Building[idx].y);
            maxY = max(maxY, Building[idx].y);
        }

        return {point(minX, minY), point(maxX, minY), point(maxX, maxY), point(minX, maxY)};
    }

    double calculateRectanglePerimeter(const vector<int> &indices)
    {
        if (indices.empty())
            return 0;

        double minX = Building[indices[0]].x, maxX = Building[indices[0]].x;
        double minY = Building[indices[0]].y, maxY = Building[indices[0]].y;

        for (int idx : indices)
        {
            minX = min(minX, Building[idx].x);
            maxX = max(maxX, Building[idx].x);
            minY = min(minY, Building[idx].y);
            maxY = max(maxY, Building[idx].y);
        }

        return 2 * ((maxX - minX) + (maxY - minY));
    }

    void evaluation(const vector<int> &selected)
    {
        if (selected.size() < mink)
            return;

        double perimeter = calculateRectanglePerimeter(selected);
        double totalBuildingcost = 0;
        for (int idx : selected)
        {
            totalBuildingcost += Building[idx].cost;
        }
        double totalcost = perimeter + totalBuildingcost;
        if (totalcost < bestval)
        {
            bestval = totalcost;
            bestpolygon = createrectangle(selected);
        }
    }

    vector<int> greedysoln()
    {
        vector<int> result;
        vector<bool> used(n, false);
        vector<int> indices(n);
        iota(indices.begin(), indices.end(), 0);
        sort(indices.begin(), indices.end(), [&](int a, int b)
             { return Building[a].cost < Building[b].cost; });

        for (int i = 0; i < mink && i < n; i++)
        {
            result.push_back(indices[i]);
            used[indices[i]] = true;
        }

        for (int i = mink; i < n && i < mink + 10; i++)
        {
            if (Building[indices[i]].cost < 0)
            {
                vector<int> temp = result;
                temp.push_back(indices[i]);

                double currentCost = calculateRectanglePerimeter(result);
                for (int idx : result)
                    currentCost += Building[idx].cost;

                double newCost = calculateRectanglePerimeter(temp);
                for (int idx : temp)
                    newCost += Building[idx].cost;

                if (newCost < currentCost)
                {
                    result = temp;
                }
            }
        }
        return result;
    };

    vector<int> selectAllNegativeCosts()
    {
        vector<int> negativeCost;
        for (int i = 0; i < n; i++)
        {
            if (Building[i].cost < 0)
            {
                negativeCost.push_back(i);
            }
        }

        if (negativeCost.size() >= mink)
        {
            return negativeCost;
        }

        vector<int> positiveCost;
        for (int i = 0; i < n; i++)
        {
            if (Building[i].cost >= 0)
            {
                positiveCost.push_back(i);
            }
        }

        sort(positiveCost.begin(), positiveCost.end(), [&](int a, int b)
             { return Building[a].cost < Building[b].cost; });

        vector<int> result = negativeCost;
        for (int i = 0; i < positiveCost.size() && result.size() < mink; i++)
        {
            result.push_back(positiveCost[i]);
        }

        return result;
    }

    void slidingwindow(bool useX)
    {
        vector<int> order(n);
        iota(order.begin(), order.end(), 0);
        if (useX)
        {
            sort(order.begin(), order.end(),
                 [&](int a, int b)
                 {
                     return Building[a].x < Building[b].x;
                 });
        }
        else
        {
            sort(order.begin(), order.end(),
                 [&](int a, int b)
                 {
                     return Building[a].y < Building[b].y;
                 });
        }

        for (int i = 0; i + mink <= n; i++)
        {
            vector<int> window;
            window.reserve(mink);
            for (int j = i; j < i + mink; j++)
            {
                window.push_back(order[j]);
            }
            evaluation(window);
        }
    }

    vector<vector<int>> kMeansClustering(int kClusters, int maxIter = 100)
    {
        vector<Centroid> centroids(kClusters);
        vector<int> assignment(n, -1);
        vector<vector<int>> clusters(kClusters);

        mt19937 rng(42);
        uniform_int_distribution<int> uni(0, n - 1);
        for (int i = 0; i < kClusters; ++i)
        {
            int idx = uni(rng);
            centroids[i] = {Building[idx].x, Building[idx].y};
        }

        for (int iter = 0; iter < maxIter; ++iter)
        {
            bool changed = false;
            for (int i = 0; i < n; ++i)
            {
                double minDist = 1e18;
                int best = -1;
                for (int j = 0; j < kClusters; ++j)
                {
                    double dx = Building[i].x - centroids[j].x;
                    double dy = Building[i].y - centroids[j].y;
                    double d = dx * dx + dy * dy;
                    if (d < minDist)
                    {
                        minDist = d;
                        best = j;
                    }
                }
                if (assignment[i] != best)
                {
                    assignment[i] = best;
                    changed = true;
                }
            }

            vector<double> sumX(kClusters, 0), sumY(kClusters, 0);
            vector<int> count(kClusters, 0);
            for (int i = 0; i < n; ++i)
            {
                int cl = assignment[i];
                sumX[cl] += Building[i].x;
                sumY[cl] += Building[i].y;
                count[cl]++;
            }

            for (int j = 0; j < kClusters; ++j)
            {
                if (count[j] > 0)
                {
                    centroids[j].x = sumX[j] / count[j];
                    centroids[j].y = sumY[j] / count[j];
                }
            }

            if (!changed)
                break;
        }

        for (int i = 0; i < n; ++i)
        {
            clusters[assignment[i]].push_back(i);
        }

        return clusters;
    }

public:
    polygonoptimizer(vector<building> &Building, int minK)
        : Building(Building), n(Building.size()), mink(minK), bestval(1e18) {}

    pair<double, vector<point>> solve()
    {
        evaluation(selectAllNegativeCosts());
        evaluation(greedysoln());
        slidingwindow(true);  // x-axis
        slidingwindow(false); // y-axis

        vector<int> indices(n);
        iota(indices.begin(), indices.end(), 0);
        sort(indices.begin(), indices.end(), [&](int a, int b)
             { return Building[a].cost < Building[b].cost; });
        evaluation(vector<int>(indices.begin(), indices.begin() + mink));

        for (int kClusters : {3, 5, 10})
        {
            auto clusters = kMeansClustering(kClusters);
            for (const auto &cluster : clusters)
            {
                if (cluster.size() >= mink)
                {
                    evaluation(cluster);
                }
            }
        }

        return {bestval, bestpolygon};
    }
};

int main()
{
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    int N, K;
    ifstream inputFile("C:/Users/Lenovo/large_input.txt");
    if (!inputFile.is_open())
    {
        cerr << "Error opening input.txt" << endl;
        return 1;
    }

    inputFile >> N >> K;
    vector<building> buildings(N);
    for (int i = 0; i < N; i++)
    {
        inputFile >> buildings[i].x >> buildings[i].y >> buildings[i].cost;
        buildings[i].id = i;
    }
    inputFile.close();
    polygonoptimizer solver(buildings, K);
    pair<double, vector<point>> ans = solver.solve();

    cout << fixed << setprecision(6) << ans.first << endl;
    if (!ans.second.empty())
    {
        int n = ans.second.size();
        for (int i = 0; i < n; i++)
        {
            int next = (i + 1) % n;
            cout << fixed << setprecision(6)
                 << ans.second[i].x << " " << ans.second[i].y << " "
                 << ans.second[next].x << " " << ans.second[next].y << endl;
        }
    }

    return 0;
}
