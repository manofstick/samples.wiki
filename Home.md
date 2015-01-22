points

```
#include "../../point_search.h"
#include <iterator>
#include <vector>
#include <algorithm>
#include <tuple>
#include <memory>

typedef std::vector<int8_t>  Ids;
typedef std::vector<int32_t> Ranks;
typedef std::vector<float>   Floats;
typedef std::vector<Point>   Points;

typedef std::unique_ptr<Ids>    IdsPtr;
typedef std::unique_ptr<Ranks>  RanksPtr;
typedef std::unique_ptr<Floats> FloatsPtr;
typedef std::unique_ptr<Points> PointsPtr;

typedef std::tuple<IdsPtr, RanksPtr, FloatsPtr, FloatsPtr> FlattenedPoints;

struct SearchContext
{
	SearchContext(const Point* points_begin, const Point* points_end);
	int32_t search(const Rect& rect, const int32_t count, Point* out_points);

	bool good;

	std::tuple<float, float, FlattenedPoints>  a;
	std::tuple<float, float, FlattenedPoints> b1;
	std::tuple<float, float, FlattenedPoints> b2;
	std::tuple<float, float, FlattenedPoints> c1;
	std::tuple<float, float, FlattenedPoints> c2;
	std::tuple<float, float, FlattenedPoints> c3;
	std::tuple<float, float, FlattenedPoints> c4;
	std::tuple<float, float, FlattenedPoints> d1;
	std::tuple<float, float, FlattenedPoints> d2;
	std::tuple<float, float, FlattenedPoints> d3;
	std::tuple<float, float, FlattenedPoints> d4;
	std::tuple<float, float, FlattenedPoints> d5;
	std::tuple<float, float, FlattenedPoints> d6;
	std::tuple<float, float, FlattenedPoints> d7;
	std::tuple<float, float, FlattenedPoints> d8;
};

std::tuple<float, float, FlattenedPoints> create_flattened(const Point* points_begin, const Point* points_end)
{
	auto rankedAll = PointsPtr(new Points(points_begin, points_end));
	sort(begin(*rankedAll), end(*rankedAll), [](const Point& a, const Point& b){ return a.rank < b.rank; });

	auto size = rankedAll->size();

	auto ids   = IdsPtr   (new Ids   (size));
	auto ranks = RanksPtr (new Ranks (size));
	auto xs    = FloatsPtr(new Floats(size));
	auto ys    = FloatsPtr(new Floats(size));

	for (auto i = 0; i < size; ++i)
	{
		(*ids)  [i] = (*rankedAll)[i].id;
		(*ranks)[i] = (*rankedAll)[i].rank;
		(*xs)   [i] = (*rankedAll)[i].x;
		(*ys)   [i] = (*rankedAll)[i].y;
	}

	return std::tuple<float, float, FlattenedPoints>(points_begin->x, (points_end-1)->x, FlattenedPoints(IdsPtr(ids.release()), RanksPtr(ranks.release()), FloatsPtr(xs.release()), FloatsPtr(ys.release())));
}

SearchContext::SearchContext(const Point* points_begin, const Point* points_end)
{
	if (points_begin == points_end)
	{
		good = false;
		return;
	}
	good = true;

	auto x_sorted = PointsPtr(new Points(points_begin, points_end));
	sort(begin(*x_sorted), end(*x_sorted), [](const Point& a, const Point& b){ return a.x < b.x; });

	auto point_count = x_sorted->size();

	auto one_eighth_count   = point_count / 8 * 1;
	auto two_eights_count   = point_count / 8 * 2;
	auto three_eighth_count = point_count / 8 * 3;
	auto four_eights_count  = point_count / 8 * 4;
	auto five_eighth_count  = point_count / 8 * 5;
	auto six_eights_count   = point_count / 8 * 6;
	auto seven_eighth_count = point_count / 8 * 7;

	auto zero_eighth  = &(*(x_sorted.get()))[0];
	auto one_eighth   = zero_eighth + one_eighth_count;
	auto two_eights   = zero_eighth + two_eights_count;
	auto three_eighth = zero_eighth + three_eighth_count;
	auto four_eights  = zero_eighth + four_eights_count;
	auto five_eighth  = zero_eighth + five_eighth_count;
	auto six_eights   = zero_eighth + six_eights_count;
	auto seven_eighth = zero_eighth + seven_eighth_count;
	auto eight_eighth = zero_eighth + point_count;

	a = create_flattened(zero_eighth, eight_eighth);

	b1 = create_flattened(zero_eighth, four_eights);
	b2 = create_flattened(four_eights, eight_eighth);

	c1 = create_flattened(zero_eighth, two_eights);
	c2 = create_flattened(two_eights,  four_eights);
	c3 = create_flattened(four_eights, six_eights);
	c4 = create_flattened(six_eights,  eight_eighth);

	d1 = create_flattened(zero_eighth,  one_eighth);
	d2 = create_flattened(one_eighth,   two_eights);
	d3 = create_flattened(two_eights,   three_eighth);
	d4 = create_flattened(three_eighth, four_eights);
	d5 = create_flattened(four_eights,  five_eighth);
	d6 = create_flattened(five_eighth,  six_eights);
	d7 = create_flattened(six_eights,   seven_eighth);
	d8 = create_flattened(seven_eighth, eight_eighth);
}

void create_point(Point* pt, int8_t* ids, int32_t* ranks, float* xs, float* ys, Points::size_type idx)
{
	pt->id   = ids[idx];
	pt->rank = ranks[idx];
	pt->x    = xs[idx];
	pt->y    = ys[idx];
}

int32_t searchy(const Rect& r, const int32_t count, Point* out_points, const FlattenedPoints& points)
{
	using namespace std;

	auto& ids_   = get<0>(points);
	auto& ranks_ = get<1>(points);
	auto& xs_    = get<2>(points);
	auto& ys_    = get<3>(points);

	auto pointsCounts = (*ids_).size();
	if (pointsCounts == 0)
		return 0;

	int8_t*  ids   = &(*(ids_  .get()))[0];
	int32_t* ranks = &(*(ranks_.get()))[0];
	float*   xs    = &(*(xs_   .get()))[0];
	float*   ys    = &(*(ys_   .get()))[0];

	int32_t result_count = 0;

	register auto rect = r;
	for (Points::size_type i = 0; i < pointsCounts; ++i)
	{
		if (rect.ly <= ys[i] && rect.hy >= ys[i] && rect.lx <= xs[i] && rect.hx >= xs[i])
		{
			create_point(out_points++, ids, ranks, xs, ys, i);
			if (++result_count == count)
				break;
		}
	}
	return result_count;
}

int32_t SearchContext::search(const Rect& rect, const int32_t count, Point* out_points)
{
	using namespace std;

	if (!good)
		return 0;

	if (rect.hx < get<1>(b1))
	{
		if (rect.hx <= get<1>(c1))
		{
			if (rect.hx <= get<1>(d1))
				return searchy(rect, count, out_points, get<2>(d1));
			if (rect.lx > get<1>(d1))
				return searchy(rect, count, out_points, get<2>(d2));
			return searchy(rect, count, out_points, get<2>(c1));
		}
		if (rect.lx > get<1>(c1))
		{
			if (rect.hx <= get<1>(d3))
				return searchy(rect, count, out_points, get<2>(d3));
			if (rect.lx > get<1>(d3))
				return searchy(rect, count, out_points, get<2>(d4));
			return searchy(rect, count, out_points, get<2>(c2));
		}
		return searchy(rect, count, out_points, get<2>(b1));
	}
	if (rect.lx > get<1>(b1))
	{
		if (rect.hx <= get<1>(c3))
		{
			if (rect.hx <= get<1>(d5))
				return searchy(rect, count, out_points, get<2>(d5));
			if (rect.lx > get<1>(d5))
				return searchy(rect, count, out_points, get<2>(d6));
			return searchy(rect, count, out_points, get<2>(c3));
		}
		if (rect.lx > get<1>(c3))
		{
			if (rect.hx <= get<1>(d7))
				return searchy(rect, count, out_points, get<2>(d7));
			if (rect.lx > get<1>(d7))
				return searchy(rect, count, out_points, get<2>(d8));
			return searchy(rect, count, out_points, get<2>(c4));
		}
		return searchy(rect, count, out_points, get<2>(b2));
	}

	return searchy(rect, count, out_points, get<2>(a));
}

extern "C" __declspec(dllexport)
SearchContext* __stdcall
create(const Point* points_begin, const Point* points_end)
{
	return new SearchContext(points_begin, points_end);
}

extern "C" __declspec(dllexport)
int32_t __stdcall
search(SearchContext* sc, const Rect rect, const int32_t count, Point* out_points)
{
	return sc->search(rect, count, out_points);
}

extern "C" __declspec(dllexport)
SearchContext* __stdcall
destroy(SearchContext* sc)
{
	delete sc;
	return nullptr;
}
```



points 2
```
#include "../../point_search.h"
#include <iterator>
#include <vector>
#include <algorithm>
#include <tuple>
#include <memory>
#include <unordered_set>
#include "ppl.h"

using namespace std;
using concurrency::parallel_sort;

struct Coordinate {
	Coordinate() {}
	Coordinate(float x, float y) { this->x = x; this->y = y; }
	float x;
	float y;
};

typedef std::vector<Coordinate> Coordinates;
typedef std::vector<int8_t>		Ids;
typedef std::vector<int32_t>	Ranks;

typedef std::vector<Point>   Points;
typedef std::unique_ptr<Points> PointsPtr;

auto sortByRank = [](const Point& a, const Point& b) { return a.rank < b.rank; };
auto sortByX    = [](const Point& a, const Point& b) { return a.x    < b.x;    };
auto sortByY    = [](const Point& a, const Point& b) { return a.y    < b.y;    };

struct OrderedPoints {
private:
	Points _by_rank;
	Points _by_x;
	Points _by_y;

public:
	OrderedPoints(Points& points, bool sortedByRank)
	{
		_by_rank.swap(points);
		_by_x = _by_rank;
		_by_y = _by_rank;

		if (!sortedByRank)
			parallel_sort(_by_rank.begin(), _by_rank.end(), sortByRank);
		parallel_sort(_by_x.begin(), _by_x.end(), sortByX);
		parallel_sort(_by_y.begin(), _by_y.end(), sortByY);
	}

	const Points& ByRank() 	{ return _by_rank; }
	const Points& ByX()		{ return _by_x; }
	const Points& ByY()		{ return _by_y;	}
};

typedef std::list<std::function<void()>> VoidFunctions;

typedef std::shared_ptr<OrderedPoints> OrderedPointsSPtr;

struct Surface;
typedef unique_ptr<Surface> SurfacePtr;

struct Surface
{
	Surface(OrderedPointsSPtr lazyPoints, bool isVertical, VoidFunctions& creators)
	{
		const auto& byRank = lazyPoints->ByRank();

		auto pointCount = byRank.size();
		if (pointCount == 0)
			return;

		_rankings = Ranks(byRank.size());
		for (int i = 0; i < _rankings.size(); ++i)
		{
			_rankings[i] = byRank[i].rank;
		}

		_area = Rect();
		_area.lx = lazyPoints->ByX().front().x;
		_area.hx = lazyPoints->ByX().back().x;
		_area.ly = lazyPoints->ByY().front().y;
		_area.hy = lazyPoints->ByY().back().y;

		auto midPoint = pointCount / 2;
		if (midPoint < 1000) // TODO: Make a constant or remove or something
			return;

		if (!isVertical)
		{
			auto addLeft = [&, lazyPoints, midPoint](){
				auto count = midPoint;
				auto points = Points(count);
				auto byX = lazyPoints->ByX();
				for (auto i = 0; i < count; ++i)
					points[i] = byX[i];

				_left = SurfacePtr(new Surface(OrderedPointsSPtr(new OrderedPoints(points, false)), false, creators));
			};
			creators.push_back(addLeft);

			auto addRight = [&, lazyPoints, pointCount, midPoint](){
				auto count = pointCount - midPoint;
				auto points = Points(count);
				auto byX = lazyPoints->ByX();
				for (auto i = 0; i < count; ++i)
					points[i] = byX[midPoint+i];

				_right = SurfacePtr(new Surface(OrderedPointsSPtr(new OrderedPoints(points, false)), false, creators));
			};
			creators.push_back(addRight);
		}

		auto addBottom = [&, lazyPoints, midPoint](){
			auto count = midPoint;
			auto points = Points(count);
			auto byY = lazyPoints->ByY();
			for (auto i = 0; i < count; ++i)
				points[i] = byY[i];

			_bottom = SurfacePtr(new Surface(OrderedPointsSPtr(new OrderedPoints(points, false)), true, creators));
		};
		creators.push_back(addBottom);

		auto addTop = [&, lazyPoints, pointCount, midPoint](){
			auto count = pointCount - midPoint;
			auto points = Points(count);
			auto byY = lazyPoints->ByY();
			for (auto i = 0; i < count; ++i)
				points[i] = byY[midPoint + i];

			_top = SurfacePtr(new Surface(OrderedPointsSPtr(new OrderedPoints(points, false)), true, creators));
		};
		creators.push_back(addTop);
	}

	SurfacePtr _left;
	SurfacePtr _right;
	SurfacePtr _top;
	SurfacePtr _bottom;

	Rect _area;
	Ranks _rankings;
};

struct SearchContext
{
	int32_t _points_count;
	Coordinates _coordinates;
	Ids _ids;

	SurfacePtr _topLevel;

	void make(SurfacePtr& surface, Points& points, bool isVertical, VoidFunctions& creators)
	{
		parallel_sort(begin(points), end(points), sortByRank);
	}

	SearchContext(const Point* points_begin, const Point* points_end)
		: _points_count(0)
	{
		auto rankedAll = Points(points_begin, points_end);
		parallel_sort(begin(rankedAll), end(rankedAll), sortByRank);

		auto points_count = rankedAll.size();
		if (points_count > std::numeric_limits<int32_t>::max())
			return;

		_points_count = (int)points_count;
		auto coordinates = Coordinates(_points_count);
		auto ids = Ids(_points_count);
		for (Points::size_type i = 0; i < _points_count; ++i)
		{
			auto& pt = rankedAll[i];
			if (pt.rank != i) // !! NB. We rely on the rank being just an index !! Another rank table could be put in at the cost of memory.
				return;
			coordinates[i] = Coordinate(pt.x, pt.y);
			ids[i] = pt.id;
		}
		_coordinates.swap(coordinates);
		_ids.swap(ids);

		auto topLevelPoints = OrderedPointsSPtr(new OrderedPoints(rankedAll, true));
		auto creators = VoidFunctions();

		_topLevel = SurfacePtr(new Surface(topLevelPoints, false, creators));

		for (auto i = 0; !creators.empty() && i < 60/*based on memory*/; ++i)
		{
			auto add_a_surface = creators.front();
			creators.pop_front();
			add_a_surface();
		}
	}

	void create_point(Point* pt, int rank)
	{
		pt->id   = _ids[rank];
		pt->rank = rank;
		pt->x    = _coordinates[rank].x;
		pt->y    = _coordinates[rank].y;
	}

	int32_t search(const SurfacePtr& surface, const Rect& rect, const int32_t count, Point* out_points)
	{
		if (surface->_left   && rect.hx < surface->_left  -> _area.hx) return search(surface->_left,   rect, count, out_points);
		if (surface->_right  && rect.lx > surface->_right -> _area.lx) return search(surface->_right,  rect, count, out_points);
		if (surface->_bottom && rect.hy < surface->_bottom-> _area.hy) return search(surface->_bottom, rect, count, out_points);
		if (surface->_top    && rect.ly > surface->_top   -> _area.ly) return search(surface->_top,    rect, count, out_points);

		using namespace std;
		int32_t result_count = 0;
		for (auto r : surface->_rankings) {
			auto const & pt = _coordinates[r];
			if (rect.ly <= pt.y && rect.hy >= pt.y && rect.lx <= pt.x && rect.hx >= pt.x)
			{
				create_point(out_points++, r);
				if (++result_count == count)
					break;
			}
		}
		return result_count;
	}

	int32_t search(const Rect& rect, const int32_t count, Point* out_points)
	{
		return search(_topLevel, rect, count, out_points);
	}
};

extern "C" __declspec(dllexport)
SearchContext* __stdcall
create(const Point* points_begin, const Point* points_end)
{
	return new SearchContext(points_begin, points_end);
}

extern "C" __declspec(dllexport)
int32_t __stdcall
search(SearchContext* sc, const Rect rect, const int32_t count, Point* out_points)
{
	return sc->search(rect, count, out_points);
}

extern "C" __declspec(dllexport)
SearchContext* __stdcall
destroy(SearchContext* sc)
{

	delete sc;
	return nullptr;
}
```


next
```
#include "../../point_search.h"

#include <vector>
#include <functional>
#include "ppl.h"

using namespace std;
using concurrency::parallel_sort;

typedef vector<const Point*> Points;

struct Surface;
typedef shared_ptr<Surface> SurfacePtr;
SurfacePtr surface_factory(Points& points, int depth);

struct PointIterator;

struct PointIterator
{
	virtual const Point* iterate() = 0;
};

struct NullIterator
	: PointIterator
{
	const Point* iterate() { return nullptr; }
};

struct AllIterator
	: PointIterator
{
	const Points& points;
	Points::const_iterator it;

	AllIterator(const Points& points)
		: points(points)
	{}

	void reset()
	{
		this->it = points.begin();
	}

	const Point* iterate()
	{
		if (it == points.end())
			return nullptr;
		auto result = *it;
		++it;
		return result;
	}
};

struct SimpleIterator
	: PointIterator
{
	const Points& points;

	Rect rect;
	Points::const_iterator it;

	SimpleIterator(const Points& points)
		: points(points)
	{}

	void reset(const Rect& rect)
	{
		this->rect = rect;
		this->it = points.begin();
		while (it != points.end() && ((*it)->x < rect.lx || (*it)->x > rect.hx || (*it)->y < rect.ly || (*it)->y > rect.hy))
			++it;
	}

	const Point* iterate()
	{
		if (it == points.end())
			return nullptr;

		auto result = *it;
		do {
			++it;
		} while (it != points.end() && ((*it)->x < rect.lx || (*it)->x > rect.hx || (*it)->y < rect.ly || (*it)->y > rect.hy));
		return result;
	}
};

struct ComplexIterator
	: PointIterator
{
	PointIterator* a;
	PointIterator* b;

	const Point* aValue;
	const Point* bValue;

	ComplexIterator()
	{

	}

	void reset(PointIterator* a, PointIterator* b)
	{
		this->a = a;
		this->b = b;

		aValue = a->iterate();
		bValue = b->iterate();
	}

	const Point* iterate()
	{
		if (aValue && (!bValue || aValue->rank < bValue->rank))
		{
			auto result = aValue;
			aValue = a->iterate();
			return result;
		}
		if (bValue)
		{
			auto result = bValue;
			bValue = b->iterate();
			return result;
		}
		return nullptr;
	}
};

struct Surface
{
	const int depth;
	Rect area;

	Surface(int depth)
		: depth(depth)
	{}

	virtual PointIterator* get_iterator(const Rect& rect) = 0;

	void sort(Points& points, function<bool(const Point*, const Point*)> f)
	{
		parallel_sort(points.begin(), points.end(), f);
	}
};


struct SimpleSurface
	: Surface
{
	Points points;

	NullIterator null_iterator;
	AllIterator all_points_iterator;
	SimpleIterator simple_iterator;

	SimpleSurface(Points& points, int depth)
		: Surface(depth)
		, all_points_iterator(this->points)
		, simple_iterator(this->points)
	{
		sort(points, [](const Point* a, const Point* b){ return a->rank < b->rank; });

		area.lx = numeric_limits<float>::max();
		area.hx = -numeric_limits<float>::max();
		area.ly = numeric_limits<float>::max();
		area.hy = -numeric_limits<float>::max();
		for (auto const pt : points)
		{
			area.lx = min(area.lx, pt->x);
			area.hx = max(area.hx, pt->x);
			area.ly = min(area.ly, pt->y);
			area.hy = max(area.hy, pt->y);
		}

		this->points.swap(points);
	}

	PointIterator* get_iterator(const Rect& rect)
	{
		if (rect.lx > area.hx || rect.hx < area.lx || rect.ly > area.hy || rect.hy < area.ly)
			return &(null_iterator);

		if (rect.lx <= area.lx && rect.hx >= area.hx && rect.ly <= area.ly && rect.hy >= area.hy)
		{
			all_points_iterator.reset();
			return &(all_points_iterator);
		}

		simple_iterator.reset(rect);
		return &(simple_iterator);
	}
};

struct ComplexSurface
	: Surface
{
	ComplexSurface(int depth)
		: Surface(depth)
	{}

	void split(Points& points, int midPoint, SurfacePtr& lower, SurfacePtr& upper)
	{
		if (midPoint == 0)
		{
			lower = SurfacePtr(new SimpleSurface(points, depth + 1));
			upper = SurfacePtr(new SimpleSurface(Points(), depth + 1));
			return;
		}

		auto upper_points = Points(points.size() - midPoint);
		copy(points.begin() + midPoint, points.end(), upper_points.begin());

		auto lower_points = Points();
		points.resize(midPoint);
		points.shrink_to_fit();
		points.swap(lower_points);

		lower = surface_factory(lower_points, depth + 1);
		upper = surface_factory(upper_points, depth + 1);
	}
};

struct ComplexSurfaceX
	: ComplexSurface
{
	SurfacePtr lhs;
	SurfacePtr rhs;

	NullIterator null_iterator;
	ComplexIterator complex_iterator;
	
	ComplexSurfaceX(Points& points, int depth)
		: ComplexSurface(depth)
	{
		sort(points, [](const Point* a, const Point* b){ return a->x < b->x; });

		area.lx = points.front()->x;
		area.hx = points.back()->x;

		area.ly = numeric_limits<float>::max();
		area.hy = -numeric_limits<float>::max();
		for (auto const pt : points)
		{
			area.ly = min(area.ly, pt->y);
			area.hy = max(area.hy, pt->y);
		}

		auto midPoint = (int)points.size() / 2;
		while (midPoint > 0 && points[midPoint]->x == points[midPoint + 1]->x)
			midPoint--;

		split(points, midPoint, lhs, rhs);
	}

	PointIterator* get_iterator(const Rect& rect)
	{
		if (rect.lx > area.hx || rect.hx < area.lx || rect.ly > area.hy || rect.hy < area.ly)
			return &(null_iterator);

		if (rect.lx > lhs->area.hx)
			return rhs->get_iterator(rect);

		if (rect.hx < rhs->area.lx)
			return lhs->get_iterator(rect);

		complex_iterator.reset(lhs->get_iterator(rect), rhs->get_iterator(rect));
		return &(complex_iterator);
	}
};

struct ComplexSurfaceY
	: ComplexSurface
{
	SurfacePtr bottom;
	SurfacePtr top;

	NullIterator null_iterator;
	ComplexIterator complex_iterator;

	ComplexSurfaceY(Points& points, int depth)
		: ComplexSurface(depth)
	{
		sort(points, [](const Point* a, const Point* b){ return a->y < b->y; });

		area.ly = points.front()->y;
		area.hy = points.back()->y;

		area.lx = numeric_limits<float>::max();
		area.hx = -numeric_limits<float>::max();
		for (auto const pt : points)
		{
			area.lx = min(area.lx, pt->x);
			area.hx = max(area.hx, pt->x);
		}

		auto midPoint = (int)points.size() / 2;
		while (midPoint > 0 && points[midPoint]->y == points[midPoint + 1]->y)
			midPoint--;

		split(points, midPoint, bottom, top);
	}

	PointIterator* get_iterator(const Rect& rect)
	{
		if (rect.lx > area.hx || rect.hx < area.lx || rect.ly > area.hy || rect.hy < area.ly)
			return &(null_iterator);

		if (rect.ly > bottom->area.hy)
			return top->get_iterator(rect);

		if (rect.hy < top->area.ly)
			return bottom->get_iterator(rect);

		complex_iterator.reset(bottom->get_iterator(rect), top->get_iterator(rect));
		return &(complex_iterator);
	}
};


SurfacePtr surface_factory(Points& points, int depth)
{
	if (points.size() < 15000)
		return SurfacePtr(new SimpleSurface(points, depth));

	if (depth % 2 == 0)
		return SurfacePtr(new ComplexSurfaceX(points, depth));

	return SurfacePtr(new ComplexSurfaceY(points, depth));
}

struct SearchContext
{
	vector<Point> point_storage;
	SurfacePtr top;

	SearchContext(const Point* points_begin, const Point* points_end)
	{
		auto points_count = points_end - points_begin;
		point_storage.resize(points_count);
		for (auto p = points_begin; p != points_end; ++p)
			point_storage[p->rank] = *p;

		Points points(point_storage.size());
		int idx = 0;
		for (const auto& pt : point_storage)
			points[idx++] = &pt;

		top = surface_factory(points, 0);
	}

	int32_t search(const Rect& rect, const int32_t count, Point* out_points)
	{
		auto found_count = 0;
		auto iterator = top->get_iterator(rect);

		for (auto p = iterator->iterate(); p; p = iterator->iterate())
		{
			*out_points = *p;
			++out_points;
			if (++found_count == count)
				break;
		}
		return found_count;
	}
};

extern "C" __declspec(dllexport) SearchContext* __stdcall create(const Point* points_begin, const Point* points_end)
{
	return new SearchContext(points_begin, points_end);
}

extern "C" __declspec(dllexport) int32_t __stdcall search(SearchContext* sc, const Rect rect, const int32_t count, Point* out_points)
{
	return sc->search(rect, count, out_points);
}

extern "C" __declspec(dllexport) SearchContext* __stdcall destroy(SearchContext* sc)
{
	delete sc;
	return nullptr;
}
```